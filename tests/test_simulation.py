from dataclasses import asdict
from itertools import cycle, islice
import csv
import json
import math
from pathlib import Path
import unittest
from unittest.mock import patch

from go_termfinder import UNANNOTATED_GO_ID, Annotations, Ontology, TermFinder
from go_termfinder.enrichment import _upper_tail
from go_termfinder.simulation import _discovery_totals, _fdr_summary

FIXTURES = Path(__file__).parent / "fixtures"


class SimulationTest(unittest.TestCase):
    def setUp(self):
        self.ontology = Ontology.from_obo(FIXTURES / "parity.obo")
        self.annotations = Annotations.from_gaf(FIXTURES / "parity.gaf")

    def test_identical_draws_match_perl_090(self):
        self.check_perl_cases(self.ontology, self.annotations, "simulation")

    def test_branching_ontology_with_varied_draws_matches_perl_090(self):
        ontology = Ontology.from_obo(FIXTURES / "branching.obo")
        annotations = Annotations.from_gaf(FIXTURES / "branching.gaf")
        self.check_perl_cases(ontology, annotations, "branching")

    def check_perl_cases(self, ontology, annotations, fixture_name):
        cases = json.loads((FIXTURES / f"{fixture_name}_cases.json").read_text())
        oracle = json.loads((FIXTURES / f"perl-0.90-{fixture_name}.json").read_text())
        for case in cases:
            with self.subTest(case=case["name"]):
                finder = TermFinder(ontology, annotations, population=case.get("population"))
                expected = oracle[case["name"]]
                with patch.object(finder, "_sample_ids", side_effect=cycle(case["draws"])) as sampler:
                    results = finder.find_terms(case["genes"], correction=case["correction"],
                                                calculate_fdr=case["calculate_fdr"])
                self.assertEqual(sampler.call_count, expected["draws"])
                self.assertEqual(list(finder.discarded_genes), expected["discarded_genes"])
                self.assertEqual(len(results), len(expected["results"]))
                for result, row in zip(results, expected["results"]):
                    for key, value in asdict(result).items():
                        if isinstance(value, float):
                            self.assertTrue(math.isclose(value, row[key], rel_tol=1e-12, abs_tol=1e-15),
                                            (key, value, row[key]))
                        else:
                            self.assertEqual(value, row[key], key)

                raw = finder.find_terms(case["genes"][:2], correction="none")[0]
                self.assertIsNone(raw.corrected_p_value)
                self.assertIsNone(raw.fdr_rate)
                self.assertIsNone(raw.num_observations)
                self.assertEqual(finder.discarded_genes, ())

    def test_simulation_correction_without_fdr(self):
        finder = TermFinder(self.ontology, self.annotations)
        with patch.object(finder, "_sample_ids", return_value=["DB1", "DB2"]) as sampler:
            result, = finder.find_terms(["FIRST", "SECOND"], correction="simulation")
        self.assertEqual(sampler.call_count, 1000)
        self.assertEqual(result.num_observations, 1000)
        self.assertEqual(result.corrected_p_value, 1.0)
        self.assertIsNone(result.fdr_rate)

    def test_seed_reproducible_for_expanded_background(self):
        finder = TermFinder(self.ontology, self.annotations, total_num_genes=8)
        kwargs = {"correction": "simulation", "calculate_fdr": True, "seed": 17}
        first = finder.find_terms(["FIRST", "SECOND"], **kwargs)
        self.assertEqual(first, finder.find_terms(["FIRST", "SECOND"], **kwargs))
        self.assertIsNotNone(first[0].fdr_rate)
        self.assertEqual(finder.total_num_genes, 8)

    def test_anonymous_background_slots_contribute(self):
        finder = TermFinder(self.ontology, self.annotations, total_num_genes=6)
        with patch.object(finder, "_sample_ids", return_value=[None, None]):
            result, = finder.find_terms(["UNKNOWN1", "UNKNOWN2"], calculate_fdr=True)
        self.assertEqual(result.go_id, UNANNOTATED_GO_ID)
        self.assertEqual(UNANNOTATED_GO_ID, "GO:XXXXXXX")
        self.assertAlmostEqual(result.p_value, 1 / 15)
        self.assertEqual(result.fdr_observations, 1)


class FdrAggregationTest(unittest.TestCase):
    def test_sweep_matches_independent_inclusive_counts(self):
        cases = [
            ([.01, .02, .05, .10], [[.015, .04, .08]]),
            ([.01, .01, .01, .05], [[.005, .03]]),
            ([.01, .02, .02, .05], [[.005, .015, .04]]),
            ([.01, .01, .02, .02, .05], [[.01, .02, .04]]),
            ([.01] * 4, [[.005], []]),
            ([.01] * 3, [[.001, .002, .003, .004, .005]]),
            ([.01, .01, .02], [[.05, .10]]),
            ([0, 0, .02, .02, .08, .11, .3, .5, 1, 1],
             [[0, 0, .02, .3, 1], [], [.01, .02, .02, .11, .11, .5, 1],
              [0, .01, .02, .05, .07, .08, .10, .11, .2, .3, .5, 1, 1], [.5, .5]]),
        ]
        for cutoffs, samples in cases:
            with self.subTest(cutoffs=cutoffs, samples=samples):
                draws = list(islice(cycle(samples), 50))
                totals = _discovery_totals(cutoffs, draws)
                observed = list(_fdr_summary(cutoffs, totals, len(draws)))
                expected = []
                for cutoff in cutoffs:
                    mean = sum(value <= cutoff for draw in draws for value in draw) / len(draws)
                    discoveries = sum(value <= cutoff for value in cutoffs)
                    rate = min(1, mean / discoveries)
                    expected.append((mean, rate, rate * discoveries))
                self.assertEqual(observed, expected)


class NumericalReferenceTest(unittest.TestCase):
    def test_perl_native_reference_tails(self):
        with (FIXTURES / "probability_references.tsv").open(newline="") as source:
            rows = list(csv.reader(source, delimiter="\t"))[1:]
        self.assertEqual(len(rows), 20)
        for x, n, m, population, _, tail in rows:
            with self.subTest(x=x, n=n, m=m, population=population):
                actual = _upper_tail(int(x), int(n), int(m), int(population))
                reference = float(tail)
                self.assertTrue(math.isclose(actual, reference, rel_tol=1e-12), (actual, reference))
