# GO-TermFinder for Python

Find Gene Ontology terms that are enriched in a list of genes. This is a
development port of [Perl GO-TermFinder 0.90](https://github.com/gsherloc/GO-TermFinder/releases/tag/v0.90).
The Python package works from Terminal or as a library. It requires Python
3.9 or later and has no runtime dependencies outside the standard library.
Graphviz is optional and is needed only to render SVG.

## Install

Use a virtual environment so the trial installation stays separate from
your other Python packages. From a checkout of this repository, run:

```sh
python3 -m venv .venv
.venv/bin/python -m pip install .
.venv/bin/python -m go_termfinder --help
```

On Windows, use `.venv\Scripts\python.exe` in place of `.venv/bin/python`.
If you downloaded a wheel (`.whl` file), give pip the path to that file in
place of the final dot in the install command.

## Run a small example

From the repository root, use the included
[ontology](tests/fixtures/parity.obo) and [annotations](tests/fixtures/parity.gaf):

```sh
.venv/bin/python -m go_termfinder --obo tests/fixtures/parity.obo --gaf tests/fixtures/parity.gaf --format tsv GENE1 GENE2 > results.tsv
```

Open `results.tsv` in a spreadsheet. It should contain one result, `GO:9000001`
(`test process`), with a raw and corrected p-value of about 0.1667. Two of
the two query genes and two of the four background genes annotate the term.
The FDR columns are blank unless you request them. Add `--fdr --seed 17`
before the gene names to try a reproducible FDR calculation.

For a browser report, replace `--format tsv` with `--format html` and redirect
to `results.html`. For a graph, use `--format svg` and redirect to `graph.svg`,
with the Graphviz `dot` command on PATH. Use `--format dot` to export the graph
description without Graphviz. The installed `go-termfinder` command accepts
the same options as `python -m go_termfinder`.

## Analyze your own genes

- **Inputs.** Supply an uncompressed OBO ontology and an uncompressed GAF
  for your organism from the same GO release. Download them from the
  [GO ontology page](https://geneontology.org/docs/download-ontology/) and
  [GO annotation page](https://geneontology.org/docs/download-go-annotations/).
  For the ontology, choose `go-basic.obo`.
- **Query.** Use `--genes-file genes.txt` in place of the gene names at the
  end of the command. Put one gene symbol, alias, or database ID per line.
  Blank lines are skipped and names resolving to the same database ID count
  once. The effective query size appears in the report.
- **Aspect.** Use `--aspect P` for biological process (the default), `F`
  for molecular function, or `C` for cellular component.
- **Background.** By default, the background is the set of database IDs
  loaded from the GAF. Use `--population background.txt` for an explicit
  list of genes eligible for your query, such as the genes assayed in an
  experiment. Query genes outside that list are excluded. Use
  `--total-num-genes N` instead to include additional unannotated background
  slots when you know the total size. The two options are mutually exclusive.
- **Statistics and filtering.** Bonferroni correction is the default. Use
  `--correction none` for raw p-values or `--correction simulation` for
  1,000 simulation draws. `--fdr` adds a separate estimate from 50 draws.
  `--cutoff` keeps p-values at or below the threshold, using corrected
  values when present.
- **Links.** For HTML, DOT, or SVG, use `--goid-url` or `--gene-url` with
  a quoted URL template containing `<REPLACE_THIS>`. For example,
  `--goid-url 'https://amigo.geneontology.org/amigo/term/<REPLACE_THIS>'`.

If Python cannot find the module, use the same Python executable for both
installation and the command. If a report has no result rows, try the
example above first, then check that your gene names resolve in the GAF,
the aspect is right, and the background and p-value cutoff fit your query.
TermFinder evaluates terms annotating at least two query genes.

## Use the Python API

Run this from the repository root after installation:

```python
from go_termfinder import Annotations, Ontology, TermFinder, write_tsv

ontology = Ontology.from_obo("tests/fixtures/parity.obo", aspect="P")
annotations = Annotations.from_gaf("tests/fixtures/parity.gaf")
finder = TermFinder(ontology, annotations)
results = finder.find_terms(["GENE1", "GENE2"], calculate_fdr=True, seed=17)

for result in results:
    print(result.go_id, result.term, result.corrected_p_value)

with open("results.tsv", "w", encoding="utf-8", newline="") as output:
    write_tsv(results, query_size=finder.query_size,
              background_size=finder.total_num_genes, file=output)
```

Reuse the finder for additional queries against the same background.
`finder.discarded_genes` lists the names discarded from the most recent
query. Each result exposes the GO ID, term, raw and corrected p-values,
query and background annotation counts, and the contributing genes.
Simulation and FDR fields are populated when requested. For other output
formats, see `write_text`, `write_html`, and `write_graph`.

### Load annotations from a database or in-memory mapping

Use `Annotations.from_mapping` with a mapping from database IDs to their
GO IDs by aspect (`P`, `F`, or `C`). Supply only positive annotations and
exclude records with the `NOT` qualifier. In the optional `names` mapping,
list the standard name first, followed by any aliases. Genes explicitly
listed in the annotation mapping count toward the default background,
including genes with an empty annotation mapping.

```python
from go_termfinder import Annotations

annotations = Annotations.from_mapping(
    {
        "DB1": {"P": {"GO:9000002"}},
        "DB2": {"P": {"GO:9000001"}},
        "DB3": {},
    },
    names={"DB1": ("GENE1", "first"), "DB2": ("GENE2",), "DB3": ("GENE3",)},
)
```

### Handle missing ontology parents

By default, `Ontology.from_obo` raises `ValueError` if a parent term is
missing from the selected aspect. If you intentionally use an incomplete
ontology, opt in to dropping those edges. The loader emits a warning
reporting how many edges it skipped. Terms below a gap can lose ancestors,
which can affect enrichment counts and p-values.

```python
from go_termfinder import Ontology

ontology = Ontology.from_obo("incomplete-go.obo", aspect="P", missing_parents="ignore")
```

The same keyword is available on the `Ontology` constructor when building an
ontology from in-memory terms. This option is available through the Python API.

### Filter the unannotated result from reports

Genes with no usable annotation in the selected aspect are counted under
the pseudo-term identified by `UNANNOTATED_GO_ID`. It can appear in
enrichment results and participates in multiple-testing correction. To hide
it from a report, filter the results after calling `find_terms`.

```python
from go_termfinder import UNANNOTATED_GO_ID, write_tsv

results = finder.find_terms(["GENE1", "GENE2"])
display_results = [result for result in results if result.go_id != UNANNOTATED_GO_ID]
write_tsv(display_results, query_size=finder.query_size, background_size=finder.total_num_genes)
```

## Run the tests

Run `python -m unittest discover -s tests -v` against the installed package.
The suite uses Perl 0.90 fixtures for enrichment, simulations, and reports.
Normal test runs require no Perl installation. To also run the live yeast
comparison, set `GOTF_PERL_ROOT` to a built Perl 0.90 checkout and, where
needed, `GOTF_PERL` to the matching Perl executable. The SVG rendering test
runs when Graphviz is installed.
