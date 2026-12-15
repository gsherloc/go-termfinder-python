import itertools
from math import comb
from pathlib import Path
from random import Random
from tempfile import TemporaryDirectory
import unittest

from go_termfinder import AmbiguousGene, Annotations, Ontology, TermFinder
from go_termfinder.enrichment import _upper_tail

FIXTURES = Path(__file__).parent / "fixtures"


class ProvidersTest(unittest.TestCase):
    def test_term_resolution_and_qualifiers(self):
        ontology = Ontology.from_obo(FIXTURES / "parity.obo", aspect="P")
        annotation = Annotations.from_gaf(FIXTURES / "parity.gaf")
        self.assertEqual(ontology.root_id, "GO:0008150")
        self.assertEqual(ontology.term("GO:9000002").go_id, "GO:9000001")
        self.assertEqual(ontology.ancestors("GO:9000002"), {"GO:0008150"})
        self.assertIsNone(ontology.term("GO:9999999"))
        self.assertRaisesRegex(ValueError, "No root", Ontology.from_obo,
                               FIXTURES / "parity.obo", aspect="F")
        self.assertEqual(annotation.go_ids("DB4", "P"), {"GO:0008150"})
        self.assertEqual(annotation.resolve("first"), "DB1")
        self.assertIsNone(annotation.resolve("ABSENT"))
        self.assertRaises(AmbiguousGene, annotation.resolve, "SHARED")

    def test_invalid_ontology_edges(self):
        base = (FIXTURES / "parity.obo").read_text()
        with TemporaryDirectory() as directory:
            path = Path(directory) / "invalid.obo"
            for parent, message in (("GO:9999999", "Missing OBO parent"),
                                    ("GO:9000001", "Cycle")):
                with self.subTest(parent=parent):
                    path.write_text(base.replace("is_a: GO:0008150", f"is_a: {parent}"))
                    self.assertRaisesRegex(ValueError, message, Ontology.from_obo, path)

    def test_annotations_from_mapping_match_gaf(self):
        from_gaf = Annotations.from_gaf(FIXTURES / "parity.gaf")
        terms = {db_id: {aspect: from_gaf.go_ids(db_id, aspect) for aspect in "PFC"
                         if from_gaf.go_ids(db_id, aspect)}
                 for db_id in from_gaf.database_ids}
        names = {"DB1": ("GENE1", "first")}
        from_memory = Annotations.from_mapping(terms, names)
        self.assertEqual(set(from_memory.database_ids), set(from_gaf.database_ids))
        for db_id in from_gaf.database_ids:
            self.assertEqual(from_memory.go_ids(db_id, "P"), from_gaf.go_ids(db_id, "P"))
        self.assertEqual(from_memory.resolve("first"), "DB1")
        self.assertEqual(from_memory.resolve("gene1"), "DB1")
        self.assertEqual(from_memory.resolve("DB2"), "DB2")
        self.assertIsNone(from_memory.resolve("ABSENT"))

        ontology = Ontology.from_obo(FIXTURES / "parity.obo", aspect="P")
        expected = TermFinder(ontology, from_gaf).find_terms(["DB1", "DB2"])
        self.assertEqual(TermFinder(ontology, from_memory).find_terms(["DB1", "DB2"]), expected)

    def test_annotations_from_mapping_validation(self):
        self.assertRaisesRegex(ValueError, "Invalid aspect", Annotations.from_mapping, {"DB1": {"X": {"GO:0008150"}}})
        self.assertRaisesRegex(ValueError, "Invalid GO ID", Annotations.from_mapping, {"DB1": {"P": {"8150"}}})
        unannotated = Annotations.from_mapping({}, {"DB9": ("GENE9",)})
        self.assertEqual(unannotated.resolve("GENE9"), "DB9")
        self.assertEqual(unannotated.go_ids("DB9", "P"), frozenset())

    def test_annotations_from_mapping_keeps_empty_genes_in_background(self):
        annotations = Annotations.from_mapping({
            "A": {"P": ["GO:9000001"]},
            "B": {"P": ["GO:9000001"]},
            "C": {},
            "D": {"P": []},
        })
        ontology = Ontology.from_obo(FIXTURES / "parity.obo", aspect="P")
        finder = TermFinder(ontology, annotations)
        self.assertEqual(set(annotations.database_ids), {"A", "B", "C", "D"})
        self.assertEqual(finder.total_num_genes, 4)
        result, = finder.find_terms(["A", "B"])
        self.assertEqual(result.go_id, "GO:9000001")
        self.assertEqual(result.p_value, 1 / 6)

    def test_missing_parents_can_be_ignored(self):
        obo = """format-version: 1.2

[Term]
id: GO:9000001
name: orphan
namespace: biological_process
is_a: GO:9999999

[Term]
id: GO:0008150
name: biological_process
namespace: biological_process
"""
        with TemporaryDirectory() as directory:
            path = Path(directory) / "gap.obo"
            path.write_text(obo)
            with self.assertWarnsRegex(UserWarning, "Ignored 1 edges"):
                ontology = Ontology.from_obo(path, missing_parents="ignore")
            self.assertEqual(ontology.root_id, "GO:0008150")
            self.assertEqual(ontology.ancestors("GO:9000001"), frozenset())
            self.assertRaisesRegex(ValueError, "missing_parents", Ontology.from_obo, path, missing_parents="drop")

    def test_gaf_malformed_lines_are_skipped(self):
        with TemporaryDirectory() as directory:
            path = Path(directory) / "annotations.gaf"
            path.write_text((FIXTURES / "parity.gaf").read_text() + "malformed\n")
            with self.assertWarnsRegex(UserWarning, "expected at least 15"):
                annotations = Annotations.from_gaf(path)
            self.assertEqual(set(annotations.database_ids), {"DB1", "DB2", "DB3", "DB4"})


class EnrichmentTest(unittest.TestCase):
    def setUp(self):
        self.ontology = Ontology.from_obo(FIXTURES / "parity.obo")
        self.annotations = Annotations.from_gaf(FIXTURES / "parity.gaf")
        self.finder = TermFinder(self.ontology, self.annotations)

    def test_perl_090_parity(self):
        # Verified with the v0.90 Perl implementation and these same fixtures.
        for genes in itertools.permutations(["FIRST", "SECOND", "SHARED"]):
            with self.subTest(genes=genes):
                result, = self.finder.find_terms(genes)
                self.assertEqual(result.go_id, "GO:9000001")
                self.assertEqual((result.query_count, result.background_count), (2, 2))
                self.assertEqual(result.annotated_genes, {"DB1": "FIRST", "DB2": "SECOND"})
                self.assertAlmostEqual(result.p_value, 1 / 6, places=14)
                self.assertEqual(result.p_value, result.corrected_p_value)
                self.assertEqual(self.finder.discarded_genes, ("SHARED",))

    def test_direct_root_counts_and_ties(self):
        results = self.finder.find_terms(["GENE1", "GENE2", "GENE3", "GENE4"], correction="none")
        self.assertEqual([result.go_id for result in results], ["GO:0008150", "GO:9000001"])
        self.assertEqual([result.p_value for result in results], [1.0, 1.0])
        self.assertTrue(all(result.corrected_p_value is None for result in results))
        self.assertEqual(results[0].annotated_genes, {"DB3": "GENE3", "DB4": "GENE4"})

    def test_background_and_query_reuse(self):
        finder = TermFinder(self.ontology, self.annotations, population=["FIRST", "SECOND", "UNKNOWN"])
        self.assertRaisesRegex(ValueError, "background population", finder.find_terms, ["GENE4"])
        result, = finder.find_terms(["FIRST", "DB1", "SECOND", "GENE4"])
        self.assertEqual(result.p_value, 1 / 3)
        self.assertEqual(finder.discarded_genes, ("GENE4",))
        expanded = TermFinder(self.ontology, self.annotations, total_num_genes=8)
        result, = expanded.find_terms(["FIRST", "SECOND"])
        self.assertEqual(result.p_value, 1 / 28)
        self.assertEqual(expanded.total_num_genes, 8)
        self.assertRaisesRegex(ValueError, "mutually exclusive", TermFinder, self.ontology,
                               self.annotations, population=[], total_num_genes=8)
        self.assertRaisesRegex(ValueError, "correction", finder.find_terms, [], correction="unsupported")

    def test_validation_oversized_query_and_recovery(self):
        for size in (-1, 1.5, True, "8"):
            with self.subTest(size=size):
                self.assertRaisesRegex(ValueError, "nonnegative integer", TermFinder,
                                       self.ontology, self.annotations, total_num_genes=size)
        self.assertRaisesRegex(TypeError, "iterable of names", self.finder.find_terms, "FIRST")
        self.assertEqual(self.finder.find_terms(["FIRST", "SECOND", "GENE3", "GENE4", "ABSENT"]), [])
        result, = self.finder.find_terms(["  FIRST  ", "", "  ", "SECOND"])
        self.assertEqual(result.annotated_genes, {"DB1": "FIRST", "DB2": "SECOND"})
        self.assertEqual(result.query_count, 2)

    def test_exact_tails_against_sample_enumeration(self):
        for population in range(1, 7):
            for sample in range(population + 1):
                subsets = list(itertools.combinations(range(population), sample))
                for successes in range(population + 1):
                    for hits in range(sample + 2):
                        expected = sum(sum(gene < successes for gene in subset) >= hits
                                       for subset in subsets) / comb(population, sample)
                        self.assertEqual(_upper_tail(hits, sample, successes, population), expected)

    def test_exact_tails_match_direct_sum_at_genome_scale(self):
        def direct(hits, sample, successes, population):
            minimum = max(0, sample - (population - successes))
            maximum = min(sample, successes)
            if hits <= minimum:
                return 1.0
            if hits > maximum:
                return 0.0
            return sum(comb(successes, count) * comb(population - successes, sample - count)
                       for count in range(hits, maximum + 1)) / comb(population, sample)

        rng = Random(5)
        for _ in range(300):
            population = rng.randint(1000, 7000)
            sample = rng.randint(1, 600)
            successes = rng.randint(0, population)
            hits = rng.randint(0, min(sample, successes) + 1)
            with self.subTest(hits=hits, sample=sample, successes=successes, population=population):
                self.assertEqual(_upper_tail(hits, sample, successes, population),
                                 direct(hits, sample, successes, population))


if __name__ == "__main__":
    unittest.main()
