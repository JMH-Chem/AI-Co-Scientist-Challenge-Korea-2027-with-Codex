"""Compare near ties under a common random-curvature background.

Fit nonnegative phase heights, integrate out the smooth background under each
curvature prior, then average profile likelihoods. The scale prior, response
and observation weights are common to all candidates for a scan.
"""

from functools import lru_cache

import numpy as np
from scipy.special import logsumexp

from pxrd.refit.smooth import coefficients

# Standard deviation of the change of slope over one segment. Units are
# fractions of the estimated background level per segment.
SCALES = (0.0, 10**-2.5, 0.01, 10**-1.5, 0.1, 10**-0.5, 1.0)
PIECES = 32


@lru_cache(maxsize=2)
def curvature(n, segments):
    """Integrate a piecewise constant random curvature twice.

    The first two missing integration constants are nuisance terms with flat
    priors. A unit coefficient in segment j adds a ramp to the slope, and
    then a constant slope of one in subsequent segments.
    """
    if not 1 <= segments < n - 2:
        raise ValueError("not enough observations for the curvature grid")
    angle = np.linspace(0, segments, n)
    u = angle - np.arange(segments)[:, None]
    effects = 0.5 * np.clip(u, 0, 1) ** 2 + np.maximum(u - 1, 0)
    effects.flags.writeable = False
    return effects


class Trend:
    """Low-rank generalized least squares after removing a free line."""

    def __init__(self, y, precision, level, segments=PIECES):
        y = np.asarray(y, float)
        w = np.asarray(precision, float)
        if (
            y.ndim != 1
            or w.shape != y.shape
            or not np.isfinite(y).all()
            or not np.isfinite(w).all()
            or np.any(w <= 0)
            or not np.isfinite(level)
            or level <= 0
        ):
            raise ValueError("finite data, positive weights and level required")
        self.root = np.sqrt(w)
        line = np.column_stack([np.ones(len(y)), np.linspace(-1, 1, len(y))])
        self.q = np.linalg.qr(self.root[:, None] * line, mode="reduced")[0]
        self.y = self.remove(y)
        z = self.remove(level * curvature(len(y), segments))
        # Work with the small covariance matrix. No dense n-by-n matrices.
        eig, vectors = np.linalg.eigh(z @ z.T)
        if not (eig > 0).all():
            raise ValueError("invalid random-curvature design")
        self.axes = (vectors.T @ z) / np.sqrt(eig[:, None])
        variance = np.square(SCALES)[:, None] * eig
        self.reduction = variance / (1 + variance)
        self.volume = np.log1p(variance).sum(axis=1)

    def remove(self, values):
        weighted = values * self.root
        return weighted - (weighted @ self.q) @ self.q.T

    def profile(self, peaks):
        """Return twice negative log profile likelihoods and fitted heights."""
        peaks = np.asarray(peaks, float)
        if (
            peaks.ndim != 2
            or peaks.shape[1:] != self.y.shape
            or not 1 <= len(peaks) <= 4
            or not np.isfinite(peaks).all()
            or np.any(peaks.max(axis=1) <= 0)
        ):
            raise ValueError("expected one to four nonzero phase profiles")
        x = self.remove(peaks / peaks.max(axis=1, keepdims=True))
        all_rows = np.vstack([x, self.y])
        projected = all_rows @ self.axes.T
        gram = all_rows @ all_rows.T
        correction = (self.reduction[:, None, :] * projected) @ projected.T
        normal = gram - correction
        amps = np.stack([coefficients(a[:-1, :-1], a[:-1, -1]) for a in normal])
        contrast = np.column_stack([amps, -np.ones(len(SCALES))])
        loss = np.einsum("ki,kij,kj->k", contrast, normal, contrast)
        return loss + self.volume, amps

    def mixture(self, peaks):
        costs, amps = self.profile(peaks)
        # Reject lower-dimensional explanations at the dominant scale.
        if amps[costs.argmin()].min() <= 1e-6:
            return None
        return float(-2 * (logsumexp(-0.5 * costs) - np.log(len(costs))))


def evidence(scan, shape, groups, incumbent):
    """Replace just the WLS part of FB using a common Fisher approximation."""
    previous = scan.fit(tuple(incumbent), shape)
    if not previous.active:
        raise ValueError("inactive incumbent mixture")
    floor = max(0.25 / scan.counts, 1e-5)
    precision = scan.counts / np.maximum(previous.mean, floor)
    trend = Trend(scan.y, precision, max(float(np.median(previous.background)), floor))
    changes = []
    for group in groups:
        rows = tuple(group)
        value = trend.mixture(scan.design(rows, shape))
        if value is None:
            if rows == tuple(incumbent):
                return [0.0] * len(groups)
            changes.append(None)
        else:
            old = (scan.energy - scan.linear(rows, shape)) * scan.counts
            changes.append(float(0.25 * (old - value)))
    rejected = min(x for x in changes if x is not None) - 3.0
    return [x if x is not None else rejected for x in changes]
