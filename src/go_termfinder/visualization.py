"""Optional Graphviz export for enrichment results."""

import json
import subprocess
import sys

from .reporting import _report_url, _selected


def _attributes(**attributes):
    return ", ".join(f"{key}={_quoted(value)}" for key, value in attributes.items())


def _quoted(value):
    return json.dumps(value, ensure_ascii=False)


def _color(value):
    for cutoff, color in (
        (1e-10, "orange"), (1e-8, "yellow"), (1e-6, "green"),
        (1e-4, "cyan"), (1e-2, "royalblue1"),
    ):
        if value <= cutoff:
            return color
    return "burlywood2"


def write_graph(results, *, ontology, annotations, file=None, format="dot", cutoff=1.0,
                goid_url=None, gene_url=None):
    """Write an enrichment graph as DOT, or as SVG using the optional dot command."""
    if format not in {"dot", "svg"}:
        raise ValueError("graph format must be dot or svg")
    shown = {row.go_id: row for row in _selected(results, cutoff)}
    nodes = set(shown)
    for go_id in shown:
        nodes.update(ontology.ancestors(go_id))

    gene_edges, genes = set(), {}
    for go_id, result in shown.items():
        for db_id, name in result.annotated_genes.items():
            for annotation_id in annotations.go_ids(db_id, ontology.aspect):
                term = ontology.term(annotation_id)
                if term is None:
                    continue
                ancestors = ontology.ancestors(term.go_id)
                if go_id == term.go_id or go_id in ancestors:
                    nodes.add(term.go_id)
                    nodes.update(ancestors)
                    genes[db_id] = name
                    gene_edges.add((term.go_id, db_id))
            if go_id == "GO:XXXXXXX":
                genes[db_id] = name
                gene_edges.add((go_id, db_id))

    lines = ['digraph enrichment {', '  node [shape=box, style=filled];']
    for go_id in sorted(nodes):
        term = ontology.term(go_id)
        result = shown.get(go_id)
        name = term.name if term else result.term
        attributes = {"label": f"{name}\n{go_id}", "fillcolor": "burlywood2"}
        if result is not None:
            value = result.p_value if result.corrected_p_value is None else result.corrected_p_value
            attributes["fillcolor"] = _color(value)
        if goid_url is not None:
            attributes["URL"] = _report_url(goid_url, go_id)
        lines.append(f"  {_quoted(go_id)} [{_attributes(**attributes)}];")
        if term:
            for parent in term.parents:
                lines.append(f"  {_quoted(parent)} -> {_quoted(go_id)};")

    for db_id, name in sorted(genes.items()):
        attributes = {"label": name, "fillcolor": "grey85"}
        if gene_url is not None:
            attributes["URL"] = _report_url(gene_url, name)
        lines.append(f"  {_quoted('gene:' + db_id)} [{_attributes(**attributes)}];")
    for go_id, db_id in sorted(gene_edges):
        lines.append(f"  {_quoted(go_id)} -> {_quoted('gene:' + db_id)};")
    dot = "\n".join([*lines, "}", ""])
    output = dot
    if format == "svg":
        try:
            output = subprocess.run(["dot", "-Tsvg"], input=dot, text=True,
                                    capture_output=True, check=True).stdout
        except FileNotFoundError as error:
            raise ValueError("SVG output requires Graphviz dot on PATH") from error
        except subprocess.CalledProcessError as error:
            raise ValueError(f"Graphviz failed: {error.stderr.strip()}") from error
        if not output.strip():
            raise ValueError("Graphviz produced no SVG output")
    stream = sys.stdout if file is None else file
    stream.write(output)
    return len(shown)
