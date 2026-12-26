"""Find separated positive Poisson residuals in an otherwise adequate public fit."""

import math

import numpy as np

POINTS = 8501
WIDTHS = (5, 11, 21, 41)
SEPARATION = 200
LIMIT = 2 * math.log(POINTS * len(WIDTHS) / 0.05)


def crossings(y, mean, counts):
    """Return inclusive grid intervals above a one-sided fixed-mean reference."""
    y, mean = (np.asarray(v, dtype=float) for v in (y, mean))
    if (
        y.shape != (POINTS,)
        or mean.shape != y.shape
        or not math.isfinite(counts)
        or counts <= 0
        or not np.isfinite(y).all()
        or not np.isfinite(mean).all()
        or y.min() < 0
    ):
        raise ValueError("unexpected normalized scan or estimated counts")
    observed = np.r_[0.0, np.cumsum(y * counts)]
    predicted = np.r_[0.0, np.cumsum(np.maximum(mean * counts, 0.05))]
    if not (np.isfinite(observed).all() and np.isfinite(predicted).all()):
        raise ValueError("invalid integrated signal")
    for width in WIDTHS:
        n = observed[width:] - observed[:-width]
        m = predicted[width:] - predicted[:-width]
        if np.any(m <= 0):
            raise ValueError("invalid integrated expectation")
        idx = np.flatnonzero(n > m)
        gap = n[idx] - m[idx]
        value = 2 * (n[idx] * np.log1p(gap / m[idx]) - gap)
        for i, score in zip(idx[value > LIMIT], value[value > LIMIT], strict=True):
            yield int(i), int(i + width - 1), float(score)


def separate(intervals):
    """Maximum number of qualifying windows, with ties broken by shorter length."""
    hits = []
    for first, last, score in sorted(intervals, key=lambda v: (v[1], -v[0])):
        if not (
            0 <= first <= last < POINTS
            and last - first + 1 in WIDTHS
            and math.isfinite(score)
            and score > LIMIT
        ):
            raise ValueError("invalid excess interval")
        if not hits or first - hits[-1]["last"] >= SEPARATION:
            hits.append(dict(first=first, last=last, deviance=score))
    return hits
