"""Hypergeometric enrichment and background handling."""

from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from math import comb
from typing import Optional

from .providers import AmbiguousGene

_UNANNOTATED = "GO:XXXXXXX"
_UNKNOWN_PREFIX = "NO_DETERMINED_DATABASE_ID_"


@dataclass(frozen=True)
class EnrichmentResult:
    go_id: str
    term: str
    p_value: float
    corrected_p_value: Optional[float]
    query_count: int
    background_count: int
    annotated_genes: dict[str, str]


def _upper_tail(hits, sample, successes, population):
    minimum = max(0, sample - (population - successes))
    maximum = min(sample, successes)
    if hits <= minimum:
        return 1.0
    if hits > maximum:
        return 0.0
    numerator = sum(comb(successes, count) * comb(population - successes, sample - count)
                    for count in range(hits, maximum + 1))
    return numerator / comb(population, sample)


class TermFinder:
    """Reuse loaded providers and background counts across queries."""

    def __init__(self, ontology, annotations, *, population=None, total_num_genes=None):
        if population is not None and total_num_genes is not None:
            raise ValueError("population and total_num_genes are mutually exclusive")
        if total_num_genes is not None and (type(total_num_genes) is not int or total_num_genes < 0):
            raise ValueError("total_num_genes must be a nonnegative integer")
        self.ontology = ontology
        self.annotations = annotations
        self.discarded_genes = ()
        if population is None:
            ids = annotations.database_ids
            self._population = None
        else:
            ids, _ = self._resolve(population)
            self._population = frozenset(ids)

        self.total_num_genes = max(len(ids), total_num_genes or 0)
        self._term_cache = {}
        self._background = Counter(go_id for db_id in ids for go_id in self._gene_terms(db_id))
        self._background[_UNANNOTATED] += self.total_num_genes - len(ids)

    def _resolve(self, genes):
        if isinstance(genes, str):
            raise TypeError("genes must be an iterable of names, not a string")
        resolved, discarded = {}, []
        for gene in genes:
            name = gene.strip()
            if not name:
                continue
            try:
                db_id = self.annotations.resolve(name)
            except AmbiguousGene:
                discarded.append(name)
                continue
            if db_id is None:
                db_id = _UNKNOWN_PREFIX + name
            resolved.setdefault(db_id, name)
        return resolved, discarded

    def _gene_terms(self, db_id):
        if db_id not in self._term_cache:
            terms = set()
            has_annotation = False
            root = self.ontology.root_id
            direct_root = False
            for go_id in self.annotations.go_ids(db_id, self.ontology.aspect):
                term = self.ontology.term(go_id)
                if term is not None:
                    has_annotation = True
                    direct_root |= term.go_id == root
                    terms.add(term.go_id)
                    terms.update(self.ontology.ancestors(term.go_id))
            if not direct_root:
                terms.discard(root)
            if not has_annotation:
                terms.add(_UNANNOTATED)
            self._term_cache[db_id] = frozenset(terms)
        return self._term_cache[db_id]

    def find_terms(self, genes, *, correction="bonferroni"):
        """Return terms ordered by raw p-value, then GO ID."""
        if correction not in {"none", "bonferroni"}:
            raise ValueError("correction must be 'none' or 'bonferroni'")
        self.discarded_genes = ()
        query, discarded = self._resolve(genes)
        if self._population is not None:
            for db_id in list(query):
                if db_id not in self._population:
                    discarded.append(query.pop(db_id))
            if discarded and not query:
                self.discarded_genes = tuple(discarded)
                raise ValueError("None of the query genes are in the background population")
        self.discarded_genes = tuple(discarded)
        if len(query) > self.total_num_genes:
            return []

        hits = defaultdict(dict)
        for db_id, name in query.items():
            for go_id in self._gene_terms(db_id):
                hits[go_id][db_id] = name
        results = []
        for go_id, matched in hits.items():
            if len(matched) < 2:
                continue
            term = self.ontology.term(go_id)
            background = self._background[go_id]
            p_value = _upper_tail(len(matched), len(query), background, self.total_num_genes)
            results.append(EnrichmentResult(go_id, term.name if term else "unannotated",
                                            p_value, None, len(matched), background, matched))
        results.sort(key=lambda result: (result.p_value, result.go_id))
        if correction == "bonferroni":
            results = [replace(result, corrected_p_value=min(1.0, result.p_value * len(results)))
                       for result in results]
        return results
