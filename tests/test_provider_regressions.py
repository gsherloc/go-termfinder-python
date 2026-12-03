from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

from go_termfinder import AmbiguousGene, Annotations, Ontology

FIXTURES = Path(__file__).parent / "fixtures"


class OntologyRegressionTest(unittest.TestCase):
    def test_invalid_ontology_aspect_and_term_id(self):
        fixture = FIXTURES / "parity.obo"
        self.assertRaisesRegex(ValueError, "aspect must be", Ontology.from_obo, fixture, aspect="X")
        with TemporaryDirectory() as directory:
            path = Path(directory, "malformed.obo")
            path.write_text(fixture.read_text().replace("id: GO:9000001", "id: invalid"))
            self.assertRaisesRegex(ValueError, "Invalid OBO term", Ontology.from_obo, path)

    def test_obsolete_stanza_order_and_multiple_parent_edges(self):
        original = (FIXTURES / "parity.obo").read_text()
        additions = """
[Term]
id: GO:9000003
name: second parent
namespace: biological_process
is_a: GO:0008150

[Term]
id: GO:9000004
name: shared child
namespace: biological_process
is_a: GO:9000001
relationship: part_of GO:9000003

[Term]
id: GO:9000005
name: obsolete before namespace
is_obsolete: true
namespace: biological_process

[Term]
id: GO:9000006
name: obsolete after namespace
namespace: biological_process
is_obsolete: true

[Term]
id: GO:9000007
name: different aspect
namespace: molecular_function
"""
        with TemporaryDirectory() as directory:
            path = Path(directory, "branching.obo")
            path.write_text(original + additions)
            ontology = Ontology.from_obo(path)
        self.assertEqual(ontology.term("GO:9000004").parents, ("GO:9000001", "GO:9000003"))
        self.assertEqual(ontology.ancestors("GO:9000004"), {"GO:0008150", "GO:9000001", "GO:9000003"})
        self.assertIsNone(ontology.term("GO:9000005"))
        self.assertIsNone(ontology.term("GO:9000006"))
        self.assertIsNone(ontology.term("GO:9000007"))


class AnnotationRegressionTest(unittest.TestCase):
    def test_zero_id_case_collisions_and_shared_aliases(self):
        records = (
            ("0", "ZERO", "ZERO_ALIAS"),
            ("DB1", "GENE1", "SHARED"),
            ("db1", "gene1", "SHARED"),
            ("DB2", "GENE2", "GENE1"),
        )
        with TemporaryDirectory() as directory:
            path = Path(directory, "annotations.gaf")
            path.write_text("".join("\t".join(("TEST", db_id, symbol, "", "GO:0008150",
                                                "PMID:1", "TAS", "", "P", "", alias,
                                                "gene", "taxon:4932", "20261203", "TEST")) + "\n"
                                    for db_id, symbol, alias in records))
            annotations = Annotations.from_gaf(path)
        self.assertEqual(annotations.resolve("0"), "0")
        self.assertEqual(annotations.resolve("zero_alias"), "0")
        self.assertEqual(annotations.resolve("DB1"), "DB1")
        self.assertEqual(annotations.resolve("db1"), "db1")
        self.assertEqual(annotations.resolve("GENE1"), "DB1")
        for name in ("Db1", "Gene1", "SHARED"):
            with self.subTest(name=name):
                self.assertRaises(AmbiguousGene, annotations.resolve, name)

    def test_blank_and_invalid_gaf_records_do_not_enter_indexes(self):
        header, row, *_ = (FIXTURES / "parity.gaf").read_text().splitlines()
        invalid = []
        for column, value in ((1, ""), (2, ""), (4, "not-a-go-id"), (8, "X")):
            fields = row.split("\t")
            fields[column] = value
            invalid.append("\t".join(fields))
        with TemporaryDirectory() as directory:
            path = Path(directory, "mixed.gaf")
            path.write_text("\n".join([header, " ", *invalid, row]) + "\n")
            with self.assertWarnsRegex(UserWarning, "invalid annotation") as warnings:
                annotations = Annotations.from_gaf(path)
        self.assertEqual(len(warnings.warnings), 4)
        self.assertEqual(annotations.database_ids, ("DB1",))
        self.assertEqual(annotations.go_ids("DB1", "P"), {"GO:9000002"})

    def test_conflicting_standard_names(self):
        rows = (FIXTURES / "parity.gaf").read_text().splitlines()
        with TemporaryDirectory() as directory:
            path = Path(directory, "conflict.gaf")
            path.write_text("\n".join(rows + [rows[1].replace("GENE1", "OTHER")]) + "\n")
            self.assertRaisesRegex(ValueError, "more than one standard name", Annotations.from_gaf, path)
