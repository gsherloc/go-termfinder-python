from dataclasses import replace
from html.parser import HTMLParser
from io import StringIO
import json
from pathlib import Path
import unittest

from go_termfinder import EnrichmentResult, write_html

FIXTURES = Path(__file__).parent / "fixtures"


class ReportTable(HTMLParser):
    def __init__(self, source):
        super().__init__()
        self.rows = []
        self.links = []
        self._row = None
        self._cell = None
        self.feed(source)

    def handle_starttag(self, tag, attrs):
        if tag == "tr":
            self._row = []
        elif tag in {"td", "th"}:
            self._cell = []
        elif tag == "a" and "href" in dict(attrs):
            self.links.append(dict(attrs)["href"])

    def handle_data(self, text):
        if self._cell is not None:
            self._cell.append(text)

    def handle_endtag(self, tag):
        if tag in {"td", "th"}:
            self._row.append("".join(self._cell))
            self._cell = None
        elif tag == "tr":
            if len(self._row) > 1:
                self._row[-1] = ", ".join(sorted(self._row[-1].split(", ")))
                self.rows.append(self._row)
            self._row = None


class HtmlReportTest(unittest.TestCase):
    def test_table_cells_and_link_destinations_match_perl_090(self):
        data = json.loads((FIXTURES / "report_cases.json").read_text())
        oracle = json.loads((FIXTURES / "perl-0.90-reports.json").read_text())
        results = {name: EnrichmentResult(**row) for name, row in data["results"].items()}
        for case in data["cases"]:
            for key, options in (
                ("html", {}),
                ("html_links", {"goid_url": "https://example.invalid/go/<REPLACE_THIS>",
                                "gene_url": "https://example.invalid/gene/<REPLACE_THIS>"}),
            ):
                with self.subTest(case=case["name"], format=key):
                    output = StringIO()
                    count = write_html((results[name] for name in case["results"]), aspect="P",
                                       query_size=data["query_size"], background_size=data["background_size"],
                                       cutoff=case.get("cutoff", 1.0), file=output, **options)
                    expected = oracle[case["name"]][key]
                    self.assertEqual(count, expected["count"])
                    observed_table, perl_table = map(ReportTable, (output.getvalue(), expected["text"]))
                    self.assertEqual(observed_table.rows, perl_table.rows)
                    self.assertEqual(sorted(observed_table.links), sorted(perl_table.links))

    def test_filtered_fdr_row_does_not_add_columns(self):
        result = EnrichmentResult("GO:9000001", "Test", .01, .02, 2, 3, {}, fdr_rate=.1)
        raw = replace(result, corrected_p_value=None, fdr_rate=None)
        output = StringIO()
        self.assertEqual(write_html([result, raw], aspect="F", query_size=2, background_size=4,
                                    cutoff=.015, file=output), 1)
        table = ReportTable(output.getvalue())
        self.assertNotIn("FDR", table.rows[0])
        self.assertEqual(len(table.rows[0]), len(table.rows[1]))

    def test_escapes_markup_and_url_values(self):
        result = EnrichmentResult("GO:9000001", "<term&>", .01, None, 2, 3, {"DB1": "<gene&>"})
        output = StringIO()
        write_html([result], aspect="P", query_size=2, background_size=4, file=output,
                   gene_url="/gene/<REPLACE_THIS>?fixed=a&b")
        text = output.getvalue()
        self.assertIn("&lt;term&amp;&gt;", text)
        self.assertIn("&lt;gene&amp;&gt;", text)
        self.assertEqual(ReportTable(text).links, ["/gene/%3Cgene%26%3E?fixed=a&b"])
        self.assertRaisesRegex(ValueError, "Report links", write_html, [result], aspect="P",
                               query_size=2, background_size=4, file=StringIO(),
                               gene_url="javascript:<REPLACE_THIS>")

    def test_rejects_invalid_aspect_and_frequency_denominator(self):
        result = EnrichmentResult("GO:9000001", "Test", .01, None, 2, 3, {})
        self.assertRaisesRegex(ValueError, "aspect must be", write_html, [], aspect="X",
                               query_size=2, background_size=4)
        self.assertRaisesRegex(ValueError, "sizes must be positive", write_html, [result], aspect="P",
                               query_size=0, background_size=4)
