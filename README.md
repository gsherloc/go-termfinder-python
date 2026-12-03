# GO-TermFinder for Python

Development port of [Perl GO-TermFinder 0.90](https://github.com/gsherloc/GO-TermFinder/releases/tag/v0.90).

This first milestone supports reading OBO and GAF, reusing providers across
queries, and hypergeometric enrichment with raw or Bonferroni-corrected
p-values. The core has no runtime dependencies outside the Python standard
library. Simulation correction, FDR, and report and visualization parity
are later milestones.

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
