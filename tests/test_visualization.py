from dataclasses import replace
from io import StringIO
from pathlib import Path
import shutil
import subprocess
import unittest
from unittest.mock import patch
from xml.etree import ElementTree

from go_termfinder import Annotations, Ontology, TermFinder, write_graph

FIXTURES = Path(__file__).parent / "fixtures"


class GraphTest(unittest.TestCase):
    def setUp(self):
        self.ontology = Ontology.from_obo(FIXTURES / "branching.obo")
        self.annotations = Annotations.from_gaf(FIXTURES / "branching.gaf")
        self.results = TermFinder(self.ontology, self.annotations).find_terms(["ALPHA", "BETA", "C", "D"])

    def draw(self, results=None, **options):
        output = StringIO()
        count = write_graph(self.results if results is None else results, ontology=self.ontology,
                            annotations=self.annotations, file=output, **options)
        return count, output.getvalue()

    def test_shared_descendant_and_direct_gene_links(self):
        count, dot = self.draw(goid_url="https://example.invalid/go/<REPLACE_THIS>",
                               gene_url="https://example.invalid/gene/<REPLACE_THIS>")
        self.assertEqual(count, 3)
        self.assertIn('"GO:9100001" -> "GO:9100003"', dot)
        self.assertIn('"GO:9100002" -> "GO:9100003"', dot)
        self.assertIn('"GO:9100003" -> "gene:DB_A"', dot)
        self.assertNotIn('"GO:9100001" -> "gene:DB_A"', dot)
        self.assertIn('"GO:9100001" -> "GO:9100004"', dot)
        self.assertIn('"GO:9100004" -> "gene:DB_C"', dot)
        self.assertIn('"GO:9100005" -> "gene:DB_D"', dot)
        self.assertEqual(dot.count('"gene:DB_A" [label='), 1)
        self.assertNotIn('GO:9100006', dot)
        self.assertIn('https://example.invalid/gene/ALPHA', dot)

    def test_cutoff_and_optional_renderer_errors(self):
        self.assertEqual(self.draw(cutoff=0)[0], 0)
        self.assertRaisesRegex(ValueError, "graph format", self.draw, format="png")
        with patch("go_termfinder.visualization.subprocess.run", side_effect=FileNotFoundError):
            self.assertRaisesRegex(ValueError, "requires Graphviz", self.draw, format="svg")
        error = subprocess.CalledProcessError(1, ["dot"], stderr="bad layout")
        with patch("go_termfinder.visualization.subprocess.run", side_effect=error):
            self.assertRaisesRegex(ValueError, "bad layout", self.draw, format="svg")

    def test_empty_svg_output_raises_before_writing(self):
        for stdout in ("", " \n"):
            with self.subTest(stdout=stdout):
                output = StringIO()
                response = subprocess.CompletedProcess(["dot", "-Tsvg"], 0, stdout=stdout)
                with patch("go_termfinder.visualization.subprocess.run", return_value=response):
                    with self.assertRaisesRegex(ValueError, "Graphviz produced no SVG output"):
                        write_graph(self.results, ontology=self.ontology, annotations=self.annotations,
                                    file=output, format="svg")
                self.assertEqual(output.getvalue(), "")

    def test_uncorrected_colors_and_unannotated_query(self):
        for value, expected in ((0, "orange"), (1e-8, "yellow"), (1e-6, "green"),
                                (1e-4, "cyan"), (1e-2, "royalblue1"), (1, "burlywood2")):
            with self.subTest(value=value):
                _, dot = self.draw([replace(self.results[0], p_value=value, corrected_p_value=None)])
                self.assertIn(f'fillcolor="{expected}"', dot)
        results = TermFinder(self.ontology, self.annotations).find_terms(["G", "H"])
        _, dot = self.draw(results)
        self.assertIn('"GO:XXXXXXX" -> "gene:DB_G"', dot)

    def test_legend_labels_and_colors(self):
        count, dot = self.draw()
        self.assertEqual(count, 3)
        self.assertIn("<B>Corrected p-value</B>", dot)
        for color, label in (
            ("orange", "p &lt;= 1e-10"),
            ("yellow", "1e-10 &lt; p &lt;= 1e-8"),
            ("green", "1e-8 &lt; p &lt;= 1e-6"),
            ("cyan", "1e-6 &lt; p &lt;= 1e-4"),
            ("royalblue1", "1e-4 &lt; p &lt;= 1e-2"),
            ("burlywood2", "p &gt; 1e-2 or context term"),
        ):
            with self.subTest(color=color):
                self.assertIn(f'<TD BGCOLOR="{color}">{label}</TD>', dot)

        raw = replace(self.results[0], corrected_p_value=None)
        self.assertIn("<B>Raw p-value</B>", self.draw([raw])[1])
        self.assertIn("<B>P-value (corrected when available)</B>",
                      self.draw([raw, self.results[1]])[1])
        self.assertNotIn("labelloc", self.draw(cutoff=0)[1])

    def test_tooltips_include_query_genes_and_available_p_values(self):
        result = replace(self.results[0], p_value=0.001, corrected_p_value=0.003,
                         annotated_genes={"DB_B": 'B "quoted"', "DB_A": "A & B"})
        _, dot = self.draw([result], goid_url="https://example.invalid/go/<REPLACE_THIS>")
        result_node = next(line for line in dot.splitlines()
                           if line.startswith(f'  "{result.go_id}" ['))
        self.assertIn("Raw p-value: 0.001 | Corrected p-value: 0.003", result_node)
        self.assertIn(r'Query genes (2): A & B, B \"quoted\"', result_node)
        self.assertIn(f'URL="https://example.invalid/go/{result.go_id}"', result_node)
        self.assertEqual(dot.count("tooltip="), 1)

        raw = replace(result, corrected_p_value=None)
        self.assertIn("Raw p-value: 0.001 | Query genes (2)", self.draw([raw])[1])
        self.assertNotIn("Corrected p-value:", self.draw([raw])[1])

    @unittest.skipUnless(shutil.which("dot"), "Graphviz is optional")
    def test_graphviz_renders_svg(self):
        count, svg = self.draw(format="svg")
        self.assertEqual(count, 3)
        root = ElementTree.fromstring(svg)
        self.assertEqual(root.tag, "{http://www.w3.org/2000/svg}svg")
        labels = {element.text for element in root.iter("{http://www.w3.org/2000/svg}text")}
        self.assertIn("shared descendant", labels)
        self.assertIn("Corrected p-value", labels)
        self.assertIn("p <= 1e-10", labels)
        tooltips = [element.attrib["{http://www.w3.org/1999/xlink}title"]
                    for element in root.iter("{http://www.w3.org/2000/svg}a")]
        self.assertEqual(len(tooltips), count)
        self.assertTrue(all("Raw p-value:" in tip and "Corrected p-value:" in tip
                            and "Query genes (" in tip for tip in tooltips))
