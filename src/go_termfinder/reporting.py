"""Plain text, TSV, and HTML reports for enrichment results."""

import csv
from html import escape
import re
import sys
from urllib.parse import quote, urlsplit

_HEADER = (
    "GOID", "TERM", "CORRECTED_PVALUE", "UNCORRECTED_PVALUE",
    "NUM_LIST_ANNOTATIONS", "LIST_SIZE", "TOTAL_NUM_ANNOTATIONS",
    "POPULATION_SIZE", "FDR_RATE", "EXPECTED_FALSE_POSITIVES", "ANNOTATED_GENES",
)


def _selected(results, cutoff):
    for result in results:
        value = result.corrected_p_value
        if (result.p_value if value is None else value) <= cutoff:
            yield result


def _genes(result):
    return ", ".join(result.annotated_genes[key] for key in sorted(result.annotated_genes))


def _fdr_cells(result):
    if result.fdr_rate is None:
        return "", ""
    count = result.expected_false_positives
    return f"{result.fdr_rate:.2%}", "" if count is None else f"{count:.2f}"


def _probability(value):
    return "" if value is None else format(value, ".15g")


def write_text(results, *, query_size, background_size, file=None, cutoff=1.0):
    """Write a plain text report to a text stream and return its result count."""
    stream = sys.stdout if file is None else file
    results = list(results)
    count = 0
    for count, result in enumerate(_selected(results, cutoff), 1):
        lines = [f"-- {count} of {len(results)} --", f"GOID\t{result.go_id}", f"TERM\t{result.term}"]
        if result.corrected_p_value is not None:
            prefix = "<" if result.num_observations == 0 else ""
            lines.append(f"CORRECTED P-VALUE\t{prefix}{_probability(result.corrected_p_value)}")
        lines.append(f"UNCORRECTED P-VALUE\t{_probability(result.p_value)}")
        rate, false_positives = _fdr_cells(result)
        if rate:
            lines.append(f"FDR_RATE\t{rate}")
        if false_positives:
            lines.append(f"EXPECTED_FALSE_POSITIVES\t{false_positives}")
        lines.extend((
            f"NUM_ANNOTATIONS\t{result.query_count} of {query_size} in the list, "
            f"vs {result.background_count} of {background_size} in the genome",
            "The genes annotated to this node are:",
            _genes(result),
        ))
        stream.write("\n".join(lines) + "\n\n")
    return count


def write_tsv(results, *, query_size, background_size, file=None, cutoff=1.0):
    """Write a TSV report, including its header even when no results pass."""
    stream = sys.stdout if file is None else file
    writer = csv.writer(stream, delimiter="\t", lineterminator="\n")
    writer.writerow(_HEADER)
    count = 0
    for count, result in enumerate(_selected(results, cutoff), 1):
        writer.writerow((
            result.go_id, result.term, _probability(result.corrected_p_value),
            _probability(result.p_value), result.query_count, query_size,
            result.background_count, background_size, *_fdr_cells(result), _genes(result),
        ))
    return count


_HTML_ASPECTS = {"P": "Process", "F": "Function", "C": "Component"}


def _report_url(template, key):
    href = template.replace("<REPLACE_THIS>", quote(key, safe=":"), 1)
    if urlsplit(href).scheme not in {"", "http", "https"}:
        raise ValueError("Report links must use HTTP, HTTPS, or a relative URL")
    return href


def _link(template, key, label):
    href = _report_url(template, key)
    return f'<a href="{escape(href)}" target="infowin" rel="noopener">{escape(label)}</a>'


def _html_probability(result):
    corrected = result.corrected_p_value
    value = _probability(result.p_value if corrected is None else corrected)
    value = re.sub(r"^(.*\.[0-9]{2}).*(e.+)$", r"\1\2", value)
    value = re.sub(r"^(0\.[0-9]{5})[0-9]*$", r"\1", value)
    if corrected is None:
        return value + " (uncorrected)"
    if result.num_observations == 0:
        return "&lt;" + value
    return value


def write_html(results, *, aspect, query_size, background_size, file=None, cutoff=1.0,
               goid_url=None, gene_url=None):
    """Write an HTML report fragment and return the number of displayed results.

    Optional URL templates can contain <REPLACE_THIS> for the GO ID or gene name.
    """
    if aspect not in _HTML_ASPECTS:
        raise ValueError("aspect must be P, F, or C")
    selected = list(_selected(results, cutoff))
    if not selected:
        return 0
    if query_size <= 0 or background_size <= 0:
        raise ValueError("report query and background sizes must be positive")

    stream = sys.stdout if file is None else file
    has_fdr = any(row.fdr_rate is not None for row in selected)
    has_raw = any(row.corrected_p_value is None for row in selected)
    headers = ["Gene Ontology term", "Cluster frequency", "Genome frequency of use",
               "P-value" if has_raw else "Corrected P-value"]
    if has_fdr:
        headers.extend(("FDR", "False Positives"))
    headers.append("Genes annotated to the term")

    rows = []
    for result in selected:
        go_label = (_link(goid_url, result.go_id, result.term) if goid_url is not None
                    else escape(f"{result.term} ({result.go_id})"))
        genes = [result.annotated_genes[key] for key in sorted(result.annotated_genes)]
        loci = ", ".join(_link(gene_url, gene, gene) if gene_url is not None else escape(gene)
                         for gene in genes)
        cells = [go_label,
                 f"{result.query_count} out of {query_size} genes, {result.query_count / query_size:.1%}",
                 f"{result.background_count} out of {background_size} genes, "
                 f"{result.background_count / background_size:.1%}",
                 _html_probability(result)]
        if has_fdr:
            cells.extend(_fdr_cells(result))
        cells.append(loci)
        rows.append("<tr>" + "".join(f"<td>{cell}</td>" for cell in cells) + "</tr>")

    caption = (f"Terms from the {_HTML_ASPECTS[aspect]} Ontology with p-value as good "
               f"or better than {_probability(cutoff)}")
    headings = "".join(f'<th scope="col">{heading}</th>' for heading in headers)
    stream.write('<h3 id="table">Result Table</h3>\n'
                 f"<table><caption>{caption}</caption><thead><tr>{headings}</tr></thead>"
                 "<tbody>" + "\n".join(rows) + "</tbody></table>\n")
    return len(selected)
