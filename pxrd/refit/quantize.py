"""Recover Poisson count scales from normalized, rounded detector intensities."""

import numpy as np


def integer_scale(y, limit=2**26):
    """Smallest common count denominator consistent with a full float32 trace.

    Restrict this to unit-normalized detector counts. A fit is accepted only if
    there are many independently informative values and the reconstruction
    rounds back exactly in every bin. Neither peak locations nor sample IDs
    are involved. Returns None for analogue or uninformative scans.
    """
    values = np.asarray(y).astype("f")
    if values.ndim != 1 or not len(values) or values.max() != 1 or values.min() < 0:
        return None
    if limit < 20 or limit > 2**26:
        raise ValueError("unsupported count range")
    obs = np.unique(values[values > 0])
    if len(obs) < 24 or obs[0] < 0.5 / limit or obs[0] > 0.125:
        return None
    x = obs.astype(float)
    ulp = np.spacing(obs).astype(float)
    # Enumerate the integer count at the lowest positive intensity. Include
    # nearby denominators when even a single-precision ULP spans many counts.
    first = 20
    grid = np.unique(np.geomspace(1, len(obs), 24).astype(int)) - 1
    while first <= limit:
        last = min(limit, max(2**14, first * 2 - 1))
        if np.count_nonzero(ulp * first < 0.25) < 20:
            break
        n_min = int(np.ceil(first * (x[0] - 0.5 * ulp[0])))
        n_max = int(np.floor(last * (x[0] + 0.5 * ulp[0])))
        radius = int(np.floor(0.5 + 0.5 * ulp[0] * last / x[0]))
        for start in range(n_min, n_max + 1, 32768):
            numbers = np.arange(start, min(start + 32768, n_max + 1))
            center = np.rint(numbers / x[0])
            raw = (center[:, None] + np.arange(-radius, radius + 1)).ravel()
            possible = raw[(raw >= first) & (raw <= last)]
            for j in grid:
                if not len(possible):
                    break
                ok = (np.rint(possible * x[j]) / possible).astype("f") == obs[j]
                possible = possible[ok]
            for m in np.unique(possible):
                if np.count_nonzero(ulp * m < 0.25) < 20:
                    return None
                if np.array_equal((np.rint(m * x) / m).astype("f"), obs):
                    return int(m)
        first = last + 1
    return None


def revise(y, current):
    """Retain an already verified scale and preserve the analogue fallback."""
    x = np.asarray(y, dtype=float)
    if not np.array_equal(x, x.astype("f")):
        return current
    if 20 <= current <= 2**26 and float(current).is_integer():
        if np.array_equal((np.rint(x * current) / current).astype("f"), x):
            return current
    return integer_scale(x) or current
