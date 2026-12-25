"""Attenuate repeated support from structurally and spectrally similar mixtures."""

import numpy as np
from scipy.spatial.distance import pdist, squareform

from pxrd.refit.choice import select


def correction(peers, expected):
    """Negative log of the effective local multiplicity for each hypothesis.

    The Bhattacharyya coefficient for product Poisson distributions is the
    exponential of minus half the squared distance between square-root rates.
    Compare only directly compatible neighbours, without transitive closure.
    """
    rates = np.asarray(expected, float)
    n = len(peers)
    if (
        rates.ndim != 2
        or n == 0
        or len(rates) != n
        or not rates.shape[1]
        or not np.isfinite(rates).all()
        or np.any(rates < 0)
    ):
        raise ValueError("expected one nonnegative count profile per mixture")
    compatible = np.zeros((n, n), dtype=bool)
    for i, group in enumerate(peers):
        if (
            i not in group
            or len(set(group)) != len(group)
            or any(type(j) is not int or not 0 <= j < n for j in group)
        ):
            raise ValueError("invalid compatibility neighbourhood")
        compatible[i, group] = True
    if not np.array_equal(compatible, compatible.T):
        raise ValueError("asymmetric compatibility")
    distance = squareform(pdist(np.sqrt(rates), "sqeuclidean"))
    weights = np.exp(-0.5 * distance) * compatible
    return -np.log(weights.sum(axis=1))


def predict(scan, shape, record):
    """Keep the FB likelihood and grouping, changing only catalogue multiplicity."""
    profiles = []
    for group in record["groups"]:
        fit = scan.fit(tuple(group), shape)
        if not fit.active:
            raise ValueError("inactive candidate")
        # Same positive count floor as the Poisson deviance.
        profiles.append(np.maximum(fit.mean * scan.counts, 0.05))
    delta = correction(record["peers"], profiles)
    score = np.asarray(record["base"], float)
    if score.shape != delta.shape:
        raise ValueError("incompatible score vector")
    return select(dict(record, base=(score + delta).tolist())), delta.tolist()
