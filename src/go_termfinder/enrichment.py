"""Hypergeometric enrichment and background handling."""

from collections import Counter, defaultdict
from dataclasses import dataclass, replace
from functools import lru_cache
from math import comb
from random import Random
from typing import Optional

from .providers import AmbiguousGene
from .simulation import CORRECTION_DRAWS, FDR_DRAWS, _discovery_totals, _fdr_summary

# Pseudo-term for genes with no annotation in the aspect. As in Perl
# GO::TermFinder it is tested like any term and can appear in results.
UNANNOTATED_GO_ID = "GO:XXXXXXX"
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
    num_observations: Optional[int] = None
    fdr_observations: Optional[float] = None
    fdr_rate: Optional[float] = None
    expected_false_positives: Optional[float] = None


@lru_cache(maxsize=8192)
def _upper_tail(hits, sample, successes, population):
    minimum = max(0, sample - (population - successes))
    maximum = min(sample, successes)
    if hits <= minimum:
        return 1.0
    if hits > maximum:
        return 0.0
    # Sum C(K, i) C(N - K, n - i) for i = hits..maximum, updating both binomial
    # coefficients from the previous term instead of recomputing them. Both
    # divisions are exact, so the sum is the same integer as before.
    with_term = comb(successes, hits)
    without_term = comb(population - successes, sample - hits)
    numerator = 0
    for count in range(hits, maximum + 1):
        numerator += with_term * without_term
        with_term = with_term * (successes - count) // (count + 1)
        if count < maximum:
            without_term = without_term * (sample - count) // (population - successes - sample + count + 1)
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
        self.query_size = 0
        if population is None:
            ids = annotations.database_ids
            self._population = None
        else:
            ids, _ = self._resolve(population)
            self._population = frozenset(ids)

        self._sampling_ids = tuple(sorted(ids))
        self.total_num_genes = max(len(ids), total_num_genes or 0)
        self._term_cache = {}
        self._background = Counter(go_id for db_id in ids for go_id in self._gene_terms(db_id))
        self._background[UNANNOTATED_GO_ID] += self.total_num_genes - len(ids)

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
                terms.add(UNANNOTATED_GO_ID)
            self._term_cache[db_id] = frozenset(terms)
        return self._term_cache[db_id]

    def _sample_ids(self, rng, size):
        """Sample distinct slots, including anonymous unannotated genes."""
        known = self._sampling_ids
        return [known[index] if index < len(known) else None
                for index in rng.sample(range(self.total_num_genes), size)]

    def _simulation_pvalues(self, rng, size):
        counts = Counter()
        for db_id in self._sample_ids(rng, size):
            counts.update(self._gene_terms(db_id) if db_id is not None else (UNANNOTATED_GO_ID,))
        return sorted(_upper_tail(count, size, self._background[go_id], self.total_num_genes)
                      for go_id, count in counts.items() if count >= 2)

    def find_terms(self, genes, *, correction="bonferroni", calculate_fdr=False, seed=None):
        """Return terms ordered by raw p-value, then GO ID.

        Simulation correction uses 1,000 draws and FDR uses 50 separate draws.
        A seed makes both operations reproducible within this implementation.
        """
        if correction not in {"none", "bonferroni", "simulation"}:
            raise ValueError("correction must be 'none', 'bonferroni', or 'simulation'")
        self.discarded_genes = ()
        self.query_size = 0
        query, discarded = self._resolve(genes)
        if self._population is not None:
            for db_id in list(query):
                if db_id not in self._population:
                    discarded.append(query.pop(db_id))
            if not query:
                self.discarded_genes = tuple(discarded)
                raise ValueError("None of the query genes are in the background population")
        self.discarded_genes = tuple(discarded)
        self.query_size = len(query)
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
        if results and (correction == "simulation" or calculate_fdr):
            rng = Random(seed)
            cutoffs = [result.p_value for result in results]
            if correction == "simulation":
                draws = (self._simulation_pvalues(rng, len(query)) for _ in range(CORRECTION_DRAWS))
                observations = _discovery_totals(cutoffs, draws, best_only=True)
                results = [replace(result, num_observations=count,
                                   corrected_p_value=max(1, count) / CORRECTION_DRAWS)
                           for result, count in zip(results, observations)]
            if calculate_fdr:
                draws = (self._simulation_pvalues(rng, len(query)) for _ in range(FDR_DRAWS))
                totals = _discovery_totals(cutoffs, draws)
                summaries = _fdr_summary(cutoffs, totals, FDR_DRAWS)
                results = [replace(result, fdr_observations=mean, fdr_rate=rate,
                                   expected_false_positives=expected)
                           for result, (mean, rate, expected) in zip(results, summaries)]
        return results
