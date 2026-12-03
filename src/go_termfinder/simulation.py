"""Aggregate simulated p-values at the observed thresholds."""

from bisect import bisect_right

CORRECTION_DRAWS = 1000
FDR_DRAWS = 50


def _discovery_totals(cutoffs, draws, *, best_only=False):
    totals = [0] * len(cutoffs)
    for draw in draws:
        matched = 0
        limit = min(1, len(draw)) if best_only else len(draw)
        for index, cutoff in enumerate(cutoffs):
            while matched < limit and draw[matched] <= cutoff:
                matched += 1
            totals[index] += matched
    return totals


def _fdr_summary(cutoffs, totals, draw_count):
    for cutoff, total in zip(cutoffs, totals):
        discoveries = bisect_right(cutoffs, cutoff)
        mean = total / draw_count
        rate = min(1.0, mean / discoveries)
        yield mean, rate, rate * discoveries
