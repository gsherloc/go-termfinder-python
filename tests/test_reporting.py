from contextlib import redirect_stdout
import csv
from dataclasses import replace
from io import StringIO
import json
from pathlib import Path
import unittest

from go_termfinder import Annotations, EnrichmentResult, Ontology, TermFinder, write_text, write_tsv

FIXTURES = Path(__file__).parent / "fixtures"


def _normalize_text_genes(report):
    lines = report.splitlines(keepends=True)
    for index, line in enumerate(lines[:-1]):
        if line == "The genes annotated to this node are:\n":
            lines[index + 1] = ", ".join(sorted(lines[index + 1].rstrip("\n").split(", "))) + "\n"
    return "".join(lines)


def _normalize_tsv_genes(report):
    rows = list(csv.reader(StringIO(report), delimiter="\t"))
    for row in rows[1:]:
        row[-1] = ", ".join(sorted(row[-1].split(", ")))
    return rows


class ReportTest(unittest.TestCase):
    def test_reports_match_perl_090(self):
        data = json.loads((FIXTURES / "report_cases.json").read_text())
        oracle = json.loads((FIXTURES / "perl-0.90-reports.json").read_text())
        results = {name: EnrichmentResult(**row) for name, row in data["results"].items()}
        for case in data["cases"]:
            for name, write, normalize in (
                ("text", write_text, _normalize_text_genes),
                ("tsv", write_tsv, _normalize_tsv_genes),
            ):
                with self.subTest(case=case["name"], format=name):
                    output = StringIO()
                    count = write((results[key] for key in case["results"]),
                                  query_size=data["query_size"], background_size=data["background_size"],
                                  cutoff=case.get("cutoff", 1.0), file=output)
                    expected = oracle[case["name"]][name]
                    self.assertEqual(count, expected["count"])
                    self.assertEqual(normalize(output.getvalue()), normalize(expected["text"]))

    def test_default_output_and_effective_query_size(self):
        finder = TermFinder(Ontology.from_obo(FIXTURES / "parity.obo"),
                            Annotations.from_gaf(FIXTURES / "parity.gaf"),
                            population=["FIRST", "SECOND", "GENE3"])
        self.assertEqual(finder.query_size, 0)
        results = finder.find_terms(["FIRST", "SECOND", "DB1", "OUTSIDE"], correction="none")
        self.assertEqual(finder.query_size, 2)
        self.assertEqual(finder.discarded_genes, ("OUTSIDE",))
        with redirect_stdout(StringIO()) as output:
            count = write_text(results, query_size=finder.query_size, background_size=finder.total_num_genes)
        self.assertEqual(count, 1)
        self.assertIn("2 of 2 in the list, vs 2 of 3 in the genome", output.getvalue())
        self.assertRaisesRegex(ValueError, "background population", finder.find_terms, ["OUTSIDE"])
        self.assertEqual(finder.query_size, 0)

    def test_tsv_escapes_delimiters_without_losing_columns(self):
        data = json.loads((FIXTURES / "report_cases.json").read_text())
        result = replace(EnrichmentResult(**data["results"]["full"]), term='Term with\ta "quote"')
        with redirect_stdout(StringIO()) as output:
            count = write_tsv([result], query_size=4, background_size=20)
        self.assertEqual(count, 1)
        header, row = list(csv.reader(StringIO(output.getvalue()), delimiter="\t"))
        self.assertEqual(len(row), len(header))
        self.assertEqual(row[1], result.term)
