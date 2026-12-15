"""Readers for Gene Ontology OBO and gene association files."""

from collections import defaultdict, deque
from dataclasses import dataclass
from pathlib import Path
import re
import warnings

_NAMESPACES = {"P": "biological_process", "F": "molecular_function", "C": "cellular_component"}
_GO_ID = re.compile(r"GO:[0-9]+")


@dataclass(frozen=True)
class Term:
    go_id: str
    name: str
    parents: tuple[str, ...]


class Ontology:
    def __init__(self, aspect, terms, aliases, *, missing_parents="error"):
        """missing_parents="ignore" drops edges to parents absent from terms,
        with a warning, instead of raising; the affected terms lose the
        ancestors above the gap."""
        if missing_parents not in {"error", "ignore"}:
            raise ValueError("missing_parents must be 'error' or 'ignore'")
        self.aspect = aspect
        missing = {(term.go_id, parent) for term in terms.values()
                   for parent in term.parents if parent not in terms}
        if missing and missing_parents == "error":
            go_id, parent = min(missing)
            raise ValueError(f"Missing OBO parent {parent} of {go_id}")
        if missing:
            warnings.warn(f"Ignored {len(missing)} edges to parents missing from the "
                          f"{_NAMESPACES[aspect]} ontology", stacklevel=2)
            terms = {go_id: Term(term.go_id, term.name, tuple(p for p in term.parents if p in terms))
                     for go_id, term in terms.items()}
        self._terms = terms
        self._aliases = aliases
        children = defaultdict(list)
        remaining = {}
        for term in terms.values():
            remaining[term.go_id] = len(term.parents)
            for parent in term.parents:
                children[parent].append(term.go_id)
        roots = [go_id for go_id, count in remaining.items() if count == 0]
        if not roots:
            raise ValueError(f"No root found for {_NAMESPACES[aspect]}")
        # Several parentless terms (e.g. after ignoring missing parents): the
        # root is the term named after the namespace, as in GO.
        named = [go_id for go_id in roots if terms[go_id].name == _NAMESPACES[aspect]]
        self.root_id = named[0] if len(roots) > 1 and named else roots[0]
        queue = deque(roots)
        self._ancestors = {}
        while queue:
            go_id = queue.popleft()
            ancestors = set(terms[go_id].parents)
            for parent in terms[go_id].parents:
                ancestors.update(self._ancestors[parent])
            self._ancestors[go_id] = frozenset(ancestors)
            for child in children[go_id]:
                remaining[child] -= 1
                if remaining[child] == 0:
                    queue.append(child)
        if len(self._ancestors) != len(terms):
            raise ValueError("Cycle in OBO parent relationships")

    @classmethod
    def from_obo(cls, path, *, aspect="P", missing_parents="error"):
        """Read the selected aspect and follow is_a and part_of edges."""
        if aspect not in _NAMESPACES:
            raise ValueError("aspect must be P, F, or C")
        terms, aliases = {}, {}
        with Path(path).open(encoding="utf-8") as source:
            for record in _obo_terms(source):
                if record.get("namespace") != [_NAMESPACES[aspect]] or "true" in record.get("is_obsolete", []):
                    continue
                go_id = record.get("id", [""])[0]
                name = record.get("name", [""])[0]
                if not _GO_ID.fullmatch(go_id) or not name:
                    raise ValueError(f"Invalid OBO term: {go_id} {name}")
                parents = [entry.split()[0] for entry in record.get("is_a", [])]
                parents.extend(entry.split()[1] for entry in record.get("relationship", [])
                               if entry.startswith("part_of "))
                terms[go_id] = Term(go_id, name.replace(chr(92), ""), tuple(dict.fromkeys(parents)))
                aliases.update((alias.split()[0], go_id) for alias in record.get("alt_id", []))
        return cls(aspect, terms, aliases, missing_parents=missing_parents)

    def term(self, go_id):
        """Return a primary term for a primary or alternative ID."""
        return self._terms.get(self._aliases.get(go_id, go_id))

    def ancestors(self, go_id):
        term = self.term(go_id)
        return self._ancestors[term.go_id] if term else frozenset()


def _obo_terms(source):
    record = None
    for raw in source:
        line = raw.strip()
        if line.startswith("[") and line.endswith("]"):
            if record is not None:
                yield record
            record = defaultdict(list) if line == "[Term]" else None
        elif record is not None and ":" in line and not line.startswith("!"):
            key, value = line.split(":", 1)
            record[key].append(value.strip())
    if record is not None:
        yield record


class AmbiguousGene(ValueError):
    """A name maps to multiple genes without a unique standard name."""


class Annotations:
    def __init__(self, terms, names, standard_names, exact_names, exact_standard):
        self._terms = terms
        self._names = names
        self._standard_names = standard_names
        self._exact_names = exact_names
        self._exact_standard = exact_standard

    @classmethod
    def from_gaf(cls, path):
        """Read legacy GAF and GAF 2.x records, excluding NOT annotations."""
        terms = defaultdict(lambda: defaultdict(set))
        names, exact_names = defaultdict(set), defaultdict(set)
        standards, exact_standard = defaultdict(set), defaultdict(set)
        registered = {}
        with Path(path).open(encoding="utf-8") as source:
            for number, line in enumerate(source, 1):
                if line.startswith("!") or not line.strip():
                    continue
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) < 15:
                    warnings.warn(f"{path} line {number}: expected at least 15 GAF columns", stacklevel=2)
                    continue
                if "NOT" in fields[3].split("|"):
                    continue
                db_id, symbol, go_id, aspect = (fields[i] for i in (1, 2, 4, 8))
                if not db_id.strip() or not symbol.strip() or not _GO_ID.fullmatch(go_id) or aspect not in _NAMESPACES:
                    warnings.warn(f"{path} line {number}: invalid annotation", stacklevel=2)
                    continue
                if db_id in registered and registered[db_id] != symbol:
                    raise ValueError(f"{db_id} maps to more than one standard name")
                if db_id not in registered:
                    registered[db_id] = symbol
                    for name in (db_id, symbol, *filter(None, fields[10].split("|"))):
                        names[name.upper()].add(db_id)
                        exact_names[name].add(db_id)
                    standards[symbol.upper()].add(db_id)
                    exact_standard[symbol].add(db_id)
                terms[db_id][aspect].add(go_id)
        return cls(terms, names, standards, exact_names, exact_standard)

    @classmethod
    def from_mapping(cls, terms, names=None):
        """Build annotations held in memory, e.g. read from a database.

        terms maps each database ID to {aspect: GO IDs}, aspect being P, F or
        C; leave NOT annotations out. names optionally maps a database ID to
        its standard name followed by any aliases. Without names a gene
        resolves only by its database ID.
        """
        annotations = defaultdict(lambda: defaultdict(set))
        for db_id, by_aspect in terms.items():
            gene_terms = annotations[db_id]
            for aspect, go_ids in by_aspect.items():
                if aspect not in _NAMESPACES:
                    raise ValueError(f"Invalid aspect {aspect!r} for {db_id}")
                for go_id in go_ids:
                    if not _GO_ID.fullmatch(go_id):
                        raise ValueError(f"Invalid GO ID {go_id!r} for {db_id}")
                    gene_terms[aspect].add(go_id)
        names = names or {}
        lookup, exact_names = defaultdict(set), defaultdict(set)
        standards, exact_standard = defaultdict(set), defaultdict(set)
        for db_id in set(annotations) | set(names):
            symbol, *aliases = names.get(db_id) or (db_id,)
            for name in (db_id, symbol, *aliases):
                lookup[name.upper()].add(db_id)
                exact_names[name].add(db_id)
            standards[symbol.upper()].add(db_id)
            exact_standard[symbol].add(db_id)
        return cls(annotations, lookup, standards, exact_names, exact_standard)

    @property
    def database_ids(self):
        return tuple(self._terms)

    def go_ids(self, database_id, aspect):
        return frozenset(self._terms.get(database_id, {}).get(aspect, ()))

    def resolve(self, name):
        key = name.upper()
        candidates = self._names.get(key, set())
        if not candidates:
            return None
        for matches in (candidates, self._exact_names.get(name, set()),
                        self._exact_standard.get(name, set()), self._standard_names.get(key, set())):
            if len(matches) == 1:
                return next(iter(matches))
        raise AmbiguousGene(f"Ambiguous gene name: {name}")
