import csv
import io
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest

FIXTURES = Path(__file__).resolve().parent / "fixtures"


class ClientTest(unittest.TestCase):
    def run_client(self, *arguments):
        return subprocess.run(
            [sys.executable, "-m", "go_termfinder", "--obo", str(FIXTURES / "parity.obo"),
             "--gaf", str(FIXTURES / "parity.gaf"), *arguments],
            text=True, capture_output=True, check=False,
        )

    def test_text_report_from_positional_names(self):
        result = self.run_client("GENE1", "GENE2")
        self.assertEqual(result.returncode, 0, result.stderr)
        self.assertIn("GOID\tGO:9000001", result.stdout)
        self.assertIn("CORRECTED P-VALUE\t0.166666666666667", result.stdout)
        self.assertIn("NUM_ANNOTATIONS\t2 of 2 in the list, vs 2 of 4 in the genome", result.stdout)

    def test_tsv_report_with_gene_files_and_seeded_fdr(self):
        with TemporaryDirectory() as directory:
            genes = Path(directory, "query.txt")
            population = Path(directory, "population.txt")
            genes.write_text("FIRST\nSECOND\nDB1\n", encoding="utf-8")
            population.write_text("FIRST\nSECOND\nGENE3\nGENE4\n", encoding="utf-8")
            args = ("--genes-file", str(genes), "--population", str(population),
                    "--format", "tsv", "--fdr", "--seed", "17")
            first = self.run_client(*args)
            second = self.run_client(*args)
        self.assertEqual(first.returncode, 0, first.stderr)
        self.assertEqual(second.returncode, 0, second.stderr)
        self.assertEqual(first.stdout, second.stdout)
        row, = csv.DictReader(io.StringIO(first.stdout), delimiter="\t")
        self.assertEqual(row["GOID"], "GO:9000001")
        self.assertEqual(row["LIST_SIZE"], "2")
        self.assertEqual(row["POPULATION_SIZE"], "4")
        self.assertTrue(row["FDR_RATE"].endswith("%"))
        self.assertEqual(row["ANNOTATED_GENES"], "FIRST, SECOND")

    def test_html_and_dot_formats(self):
        for format_name, snippet in (("html", "<table>"), ("dot", "digraph enrichment")):
            with self.subTest(format=format_name):
                result = self.run_client("--format", format_name, "--goid-url",
                                         "https://example.invalid/go/<REPLACE_THIS>", "GENE1", "GENE2")
                self.assertEqual(result.returncode, 0, result.stderr)
                self.assertIn(snippet, result.stdout)
                self.assertIn("https://example.invalid/go/GO:9000001", result.stdout)

    def test_reports_input_errors(self):
        for arguments, message in (
            ((), "provide either gene names or --genes-file"),
            (("--genes-file", "missing.txt", "GENE1"), "provide either gene names or --genes-file"),
            (("--genes-file", str(FIXTURES / "missing.txt")), "missing.txt"),
            (("--cutoff", "nan", "GENE1"), "--cutoff must be between 0 and 1"),
            (("--total-num-genes", "-1", "GENE1"), "nonnegative integer"),
        ):
            with self.subTest(arguments=arguments):
                result = self.run_client(*arguments)
                self.assertEqual(result.returncode, 2)
                self.assertIn(message, result.stderr)
                self.assertEqual(result.stdout, "")
        with TemporaryDirectory() as directory:
            genes = Path(directory, "empty.txt")
            genes.touch()
            result = self.run_client("--genes-file", str(genes))
        self.assertEqual(result.returncode, 2)
        self.assertIn("query gene list is empty", result.stderr)
