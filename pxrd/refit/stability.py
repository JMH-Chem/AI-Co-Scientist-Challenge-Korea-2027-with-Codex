"""Post-scoring paired summaries, conditional on the observed phase counts.

Only the lengths in the reference index are used. No structure, identifier or
individual correctness vector is exported. All intervals are descriptive.
"""

import math
from functools import lru_cache


def exact(gain, loss):
    """Two-sided exact McNemar probability, conditional on discordance."""
    n = gain + loss
    if n == 0:
        return 1.0
    numerator = sum(math.comb(n, i) for i in range(min(gain, loss) + 1))
    return min(1.0, (2 * numerator) / (1 << n))


def holm(probabilities):
    """Holm adjustment over the displayed family, returned in input order."""
    values = list(probabilities)
    if any(not 0 <= p <= 1 for p in values):
        raise ValueError("invalid probability")
    result = [0.0] * len(values)
    highest = 0.0
    for rank, i in enumerate(sorted(range(len(values)), key=values.__getitem__)):
        highest = max(highest, (len(values) - rank) * values[i])
        result[i] = min(1.0, highest)
    return result


@lru_cache(maxsize=4096)
def interval(triples):
    """Central 95% bootstrap interval for the net change in number correct.

    One draw in each stratum contributes -1, 0 or +1. Shift each by one,
    take the probability generating function to the stratum size, and
    convolve across strata. Compute the full empirical distribution with
    enough zero padding to prevent FFT wraparound.
    """
    import numpy as np

    n = sum(size for size, _, _ in triples)
    if (
        not n
        or any(type(x) is not int for cells in triples for x in cells)
        or any(size <= 0 or min(g, lost) < 0 or g + lost > size for size, g, lost in triples)
    ):
        raise ValueError("invalid paired outcome counts")
    bins = 1 << (2 * n).bit_length()
    product = np.ones(bins // 2 + 1, dtype=complex)
    for size, g, lost in triples:
        q = np.array([lost, size - g - lost, g], float) / size
        product *= np.fft.rfft(q, n=bins) ** size
    mass = np.fft.irfft(product, n=bins)
    if (
        np.min(mass) < -1e-10
        or np.abs(mass[2 * n + 1 :]).sum() > 1e-9
        or abs(mass.sum() - 1) > 1e-10
    ):
        raise ArithmeticError("unstable resampling distribution")
    cdf = np.cumsum(np.maximum(mass[: 2 * n + 1], 0))
    indices = np.searchsorted(cdf / cdf[-1], [0.025, 0.975])
    return (indices - n).tolist()


def paired(index, groups, ids, phases, correct):
    """Return lower triangle keyed by position of two frozen official scores."""
    if index.keys() != ids or any(
        not isinstance(v, list) or not 1 <= len(v) <= len(groups) for v in index.values()
    ):
        raise ValueError("expected a phase count for each score")
    strata = [
        {sid for sid, files in index.items() if len(files) == k} for k in range(1, len(groups) + 1)
    ]
    if tuple(map(len, strata)) != tuple(groups):
        raise ValueError("phase totals disagree with the official split")
    hits = [[s & ok for s in strata] for ok in correct]
    if [list(map(len, row)) for row in hits] != phases:
        raise ValueError("phase-wise hit counts disagree with the official scores")
    result = []
    for i, hi in enumerate(hits):
        row = []
        for hj in hits[:i]:
            # From the earlier arm (j) to arm i.
            gain = [len(a - b) for a, b in zip(hi, hj)]
            loss = [len(b - a) for a, b in zip(hi, hj)]
            bounds = interval(tuple(zip(groups, gain, loss)))
            row.append([gain, loss, bounds, exact(sum(gain), sum(loss))])
        result.append(row)
    # Count every unordered pair once, including arms with identical verdicts.
    pairs = [record for row in result for record in row]
    adjusted = holm(record[3] for record in pairs)
    for record, probability in zip(pairs, adjusted, strict=True):
        record.append(probability)
    return result
