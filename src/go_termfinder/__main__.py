"""Run GO-TermFinder from the command line."""

import argparse
from pathlib import Path

from . import Annotations, Ontology, TermFinder, write_graph, write_html, write_text, write_tsv


def _names(path):
    return path.read_text(encoding="utf-8").splitlines()


def main(argv=None):
    parser = argparse.ArgumentParser(description="Find enriched Gene Ontology terms in a list of genes.")
    parser.add_argument("--obo", required=True, type=Path, help="Gene Ontology OBO file")
    parser.add_argument("--gaf", required=True, type=Path, help="Gene association file")
    parser.add_argument("--aspect", choices=("P", "F", "C"), default="P",
                        help="GO aspect (default: P, biological process)")
    parser.add_argument("--genes-file", type=Path, help="query gene names, one per line")
    background = parser.add_mutually_exclusive_group()
    background.add_argument("--population", type=Path, help="background gene names, one per line")
    background.add_argument("--total-num-genes", type=int, help="background size including unannotated genes")
    parser.add_argument("--correction", choices=("none", "bonferroni", "simulation"), default="bonferroni")
    parser.add_argument("--fdr", action="store_true", help="calculate false discovery rates")
    parser.add_argument("--seed", type=int, help="seed for simulation and FDR draws")
    parser.add_argument("--cutoff", type=float, default=1.0, help="inclusive p-value cutoff (default: 1)")
    parser.add_argument("--format", choices=("text", "tsv", "html", "dot", "svg"), default="text")
    parser.add_argument("--goid-url", help="Term link template containing <REPLACE_THIS>")
    parser.add_argument("--gene-url", help="Gene link template containing <REPLACE_THIS>")
    parser.add_argument("genes", nargs="*", help="query gene names")
    args = parser.parse_args(argv)
    if bool(args.genes_file) == bool(args.genes):
        parser.error("provide either gene names or --genes-file")
    if args.format in {"text", "tsv"} and (args.goid_url is not None or args.gene_url is not None):
        parser.error("link templates require HTML, DOT, or SVG output")
    if not 0 <= args.cutoff <= 1:
        parser.error("--cutoff must be between 0 and 1")

    try:
        genes = _names(args.genes_file) if args.genes_file else args.genes
        if not any(gene.strip() for gene in genes):
            parser.error("the query gene list is empty")
        population = _names(args.population) if args.population else None
        ontology = Ontology.from_obo(args.obo, aspect=args.aspect)
        annotations = Annotations.from_gaf(args.gaf)
        finder = TermFinder(ontology, annotations, population=population,
                            total_num_genes=args.total_num_genes)
        results = finder.find_terms(genes, correction=args.correction,
                                    calculate_fdr=args.fdr, seed=args.seed)
        report = dict(query_size=finder.query_size, background_size=finder.total_num_genes,
                      cutoff=args.cutoff)
        if args.format == "html":
            write_html(results, aspect=ontology.aspect, goid_url=args.goid_url, gene_url=args.gene_url, **report)
        elif args.format in {"dot", "svg"}:
            write_graph(results, ontology=ontology, annotations=annotations, cutoff=args.cutoff,
                        goid_url=args.goid_url, gene_url=args.gene_url, format=args.format)
        else:
            writer = write_tsv if args.format == "tsv" else write_text
            writer(results, **report)
    except (OSError, ValueError) as error:
        parser.error(str(error))

    return 0


if __name__ == "__main__":
    raise SystemExit(main())
