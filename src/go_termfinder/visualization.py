"""Optional Graphviz export for enrichment results."""

from html import escape
import json
import subprocess
import sys

from .enrichment import UNANNOTATED_GO_ID
from .reporting import _genes, _probability, _report_url, _selected


def _attributes(**attributes):
    return ", ".join(f"{key}={_quoted(value)}" for key, value in attributes.items())


def _quoted(value):
    return json.dumps(value, ensure_ascii=False)


_PVALUE_BANDS = (
    ("1e-10", "orange"),
    ("1e-8", "yellow"),
    ("1e-6", "green"),
    ("1e-4", "cyan"),
    ("1e-2", "royalblue1"),
)
_CONTEXT_COLOR = "burlywood2"


def _color(value):
    for cutoff, color in _PVALUE_BANDS:
        if value <= float(cutoff):
            return color
    return _CONTEXT_COLOR


def _legend(shown, has_context):
    corrected = {row.corrected_p_value is not None for row in shown.values()}
    if corrected == {True}:
        title = "Corrected p-value"
    elif corrected == {False}:
        title = "Raw p-value"
    else:
        title = "P-value (corrected when available)"

    cells = []
    lower = None
    for upper, color in _PVALUE_BANDS:
        label = f"p <= {upper}" if lower is None else f"{lower} < p <= {upper}"
        cells.append(f'<TD BGCOLOR="{color}">{escape(label)}</TD>')
        lower = upper
    label = f"p > {lower}"
    if has_context:
        label += " or context term"
    cells.append(f'<TD BGCOLOR="{_CONTEXT_COLOR}">{escape(label)}</TD>')

    return (
        '  labelloc=b;',
        '  label=<<TABLE BORDER="0" CELLBORDER="1" CELLSPACING="0" CELLPADDING="5">'
        f'<TR><TD COLSPAN="{len(cells)}"><B>{title}</B></TD></TR>'
        f'<TR>{"".join(cells)}</TR></TABLE>>;',
    )


def _result_tooltip(result):
    details = [f"{result.go_id} · {result.term}", f"Raw p-value: {_probability(result.p_value)}"]
    if result.corrected_p_value is not None:
        details.append(f"Corrected p-value: {_probability(result.corrected_p_value)}")
    details.append(f"Query genes ({len(result.annotated_genes)}): {_genes(result) or 'None'}")
    return " | ".join(details)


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
            if go_id == UNANNOTATED_GO_ID:
                genes[db_id] = name
                gene_edges.add((go_id, db_id))

    lines = ['digraph enrichment {', '  node [shape=box, style=filled];']
    if shown:
        lines.extend(_legend(shown, bool(nodes - shown.keys())))
    for go_id in sorted(nodes):
        term = ontology.term(go_id)
        result = shown.get(go_id)
        name = term.name if term else result.term
        attributes = {"label": f"{name}\n{go_id}", "fillcolor": _CONTEXT_COLOR}
        if result is not None:
            value = result.p_value if result.corrected_p_value is None else result.corrected_p_value
            attributes["fillcolor"] = _color(value)
            attributes["tooltip"] = _result_tooltip(result)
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
