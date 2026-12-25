"""Compare near-tied phase mixtures with a common smooth nonnegative baseline.

Choose a cubic spline resolution on the frozen FB winner. Give every candidate
the same number of coefficients, but refit intensities and background jointly.
"""

from functools import lru_cache

import numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import nnls

from pxrd.refit.fit import deviance

INTERVALS = (8, 16, 32)


@lru_cache(maxsize=3)
def basis(n, intervals):
    """Open cubic B-splines over the entire observed angular range."""
    if intervals not in INTERVALS or n <= intervals + 3:
        raise ValueError("unsupported background resolution")
    breaks = np.linspace(0, 1, intervals + 1)
    knots = np.r_[np.zeros(3), breaks, np.ones(3)]
    matrix = BSpline.design_matrix(np.linspace(0, 1, n), knots, 3).toarray().T.copy()
    matrix.flags.writeable = False
    return matrix


def coefficients(gram, rhs):
    """Solve a nonnegative, possibly almost coincident, least-squares problem."""
    reg = max(float(np.max(np.diag(gram))), 1.0) * 1e-12
    chol = np.linalg.cholesky(gram + reg * np.eye(len(rhs)))
    projected = np.linalg.solve(chol, rhs)
    unconstrained = np.linalg.solve(chol.T, projected)
    if unconstrained.min() >= 0:
        return unconstrained
    return nnls(chol.T, projected, maxiter=10 * len(rhs))[0]


def profile(y, counts, design, initial, intervals):
    y = np.asarray(y, float)
    initial = np.asarray(initial, float)
    design = np.asarray(design, float)
    if (
        y.ndim != 1
        or initial.shape != y.shape
        or not np.isfinite(initial).all()
        or not np.isfinite(y).all()
        or y.min() < 0
        or not np.isfinite(counts)
        or counts <= 0
        or design.ndim != 2
        or not 1 <= len(design) <= 4
        or design.shape[1] != len(y)
        or not np.isfinite(design).all()
        or np.any(design.max(axis=1) <= 0)
    ):
        raise ValueError("invalid profile data")
    signals = design / design.max(axis=1, keepdims=True)
    matrix = np.vstack([signals, basis(len(y), intervals)])
    mean = initial
    best = None
    for _ in range(4):
        weights = 1.0 / np.maximum(mean, max(0.25 / counts, 1e-5))
        weighted = matrix * weights
        solution = coefficients(weighted @ matrix.T, weighted @ y)
        mean = solution @ matrix
        cost = deviance(y, mean, counts)
        if best is None or cost < best[0]:
            best = cost, solution[: len(design)]
    return best


def resolution(losses, n):
    if not losses or n < 1 or not all(k in INTERVALS and np.isfinite(v) for k, v in losses.items()):
        raise ValueError("expected finite losses at registered resolutions")
    return min(losses, key=lambda k: (losses[k] + (k + 3) * np.log(n), k))


def evidence(scan, shape, groups, incumbent):
    winner = groups.index(incumbent)
    previous = scan.fit(tuple(incumbent), shape)
    if not previous.active:
        raise ValueError("inactive FB mixture")
    peaks = scan.design(previous.rows, shape)
    trials = {k: profile(scan.y, scan.counts, peaks, previous.mean, k) for k in INTERVALS}
    selected = resolution({k: t[0] for k, t in trials.items()}, len(scan.y))
    if min(trials[selected][1]) <= 1e-6:
        return [0.0] * len(groups), selected
    changes = []
    for i, group in enumerate(groups):
        if i == winner:
            fit = previous
            dev, amps = trials[selected]
        else:
            fit = scan.fit(tuple(group), shape)
            if not fit.active:
                raise ValueError("inactive near-tie mixture")
            dev, amps = profile(
                scan.y, scan.counts, scan.design(fit.rows, shape), fit.mean, selected
            )
        # FB gives one half of its weight to Poisson cost. Do not reward
        # a collapse to a lower-dimensional mixture.
        if min(amps) <= 1e-6:
            changes.append(None)
        else:
            changes.append(float(0.25 * (fit.dev - dev)))
    rejected = min(v for v in changes if v is not None) - 3.0
    return [v if v is not None else rejected for v in changes], selected
