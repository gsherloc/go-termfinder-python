# GO-TermFinder for Python

Development port of [Perl GO-TermFinder 0.90](https://github.com/gsherloc/GO-TermFinder/releases/tag/v0.90).

The development package supports reading OBO and GAF, reusing providers across
queries, and hypergeometric enrichment with raw, Bonferroni-corrected, or
simulation-corrected p-values and optional false discovery rates (FDR).
The core uses only the Python standard library. Plain text, TSV, and HTML reports are supported, along with optional
Graphviz export.

Install from the repository with `python -m pip install .`.

```python
from go_termfinder import Annotations, Ontology, TermFinder

ontology = Ontology.from_obo("go-basic.obo", aspect="P")
annotations = Annotations.from_gaf("annotations.gaf")
finder = TermFinder(ontology, annotations)

for result in finder.find_terms(["GENE1", "GENE2"], correction="bonferroni"):
    print(result.go_id, result.term, result.corrected_p_value)
```

Pass `population` to define an explicit background gene list, or
`total_num_genes` to include additional unannotated background genes.
The finder records discarded query names in `discarded_genes`.

Run the tests against the installed package with
`python -m unittest discover -s tests -v`. Expected values in the parity
fixture were checked against Perl 0.90. Normal test runs require no Perl installation.

For simulation, pass `correction="simulation"` and optionally
`calculate_fdr=True`. A `seed` repeats Python draws for the same input
and Python runtime. Simulation correction uses 1,000 draws and FDR uses
50 separate draws, matching the Perl defaults.

The suite reuses Perl's numerical reference cases and checks FDR ties,
empty draws, capped rates, and exact cutoff inclusion independently.
The small simulation fixture checks every returned field and draw count
against captured Perl 0.90 output. To also run the live yeast comparison,
set `GOTF_PERL_ROOT` to a built Perl GO-TermFinder 0.90 checkout and, where
needed, `GOTF_PERL` to the matching Perl executable before running the tests.
Perl-specific wrapper, Storable, legacy client, and Perl GD image-map tests do not have Python equivalents
in this milestone.

### Reports

Pass the returned results to either report writer. Use the finder's effective
query size, which accounts for aliases, duplicates, and discarded names.

```python
from go_termfinder import write_tsv

results = finder.find_terms(["GENE1", "GENE2"], calculate_fdr=True, seed=17)
with open("results.tsv", "w", encoding="utf-8", newline="") as output:
    write_tsv(results, query_size=finder.query_size,
              background_size=finder.total_num_genes, file=output)
```

Use `write_text` for the plain text format. Both writers default to standard
output, accept an inclusive `cutoff`, and return the number of results
written. They order the annotated gene list by database ID for reproducibility.

### Command-line client

With the package installed, run this from the repository root:

```sh
python -m go_termfinder --obo tests/fixtures/parity.obo --gaf tests/fixtures/parity.gaf \
  --format tsv GENE1 GENE2 > results.tsv
```

Use `--format text` for a plain-text report, or `--genes-file genes.txt`
to read one gene name per line. Add `--fdr --seed 17` for a reproducible
FDR example. The installed `go-termfinder` command accepts the same options.

### HTML and graphs

Use `--format html > results.html` for a report you can open in a browser.
Use `--format svg > graph.svg` for a Graphviz-rendered graph, with `dot`
installed and on PATH. `--format dot` writes the graph description with no
Graphviz installation required. The corresponding API functions are
`write_html` and `write_graph`.

Pass `--goid-url` or `--gene-url` with a quoted template containing
`<REPLACE_THIS>` to make terms and genes clickable in HTML and SVG.
