"""Plain text and tab-separated reports for enrichment results."""

import csv
import sys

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
