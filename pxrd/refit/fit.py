"""Phase and background regression on the measurement grid."""

from dataclasses import dataclass

import numpy as np
from scipy.linalg import solveh_banded
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize_scalar, nnls

from pxrd.refit.lines import lines
from pxrd.refit.profile import Shape, estimate_counts, render


class Background:
    """Weighted projection away from a continuous linear spline on 2.5° knots."""

    def __init__(self, weight, intervals=34):
        self.w = np.asarray(weight, float)
        self.root = np.sqrt(self.w)
        count = len(self.w) - 1
        if count % intervals or count < intervals or not np.all(self.w > 0):
            raise ValueError("positive weights and equal knot spacing required")
        self.blocks = intervals
        self.step = count // intervals
        self.f = np.arange(self.step) / self.step
        self.g = 1.0 - self.f
        blocks = self.w[:-1].reshape(self.blocks, self.step)
        self.wl = blocks * self.g
        self.wr = blocks * self.f
        diag = np.r_[self.wl @ self.g, self.w[-1]]
        diag[1:] += self.wr @ self.f
        self.gram = np.stack([diag, np.r_[self.wl @ self.f, 0.0]])

    def baseline(self, x):
        x = np.asarray(x, float)
        y = x[..., :-1].reshape(-1, self.blocks, self.step)
        rhs = np.empty((len(y), self.blocks + 1))
        rhs[:, :-1] = np.einsum("bij,ij->bi", y, self.wl)
        rhs[:, -1] = x[..., -1].reshape(-1) * self.w[-1]
        rhs[:, 1:] += np.einsum("bij,ij->bi", y, self.wr)
        knot = solveh_banded(self.gram, rhs.T, lower=True, check_finite=False).T
        v = np.empty((len(y), len(self.w)))
        v[:, :-1] = (knot[:, :-1, None] * self.g + knot[:, 1:, None] * self.f).reshape(len(y), -1)
        v[:, -1] = knot[:, -1]
        return v.reshape(x.shape)

    def project(self, x):
        return (x - self.baseline(x)) * self.root


def normalized(x):
    return x / np.maximum(np.linalg.norm(x, axis=-1, keepdims=True), 1e-12)


def positive(x, y):
    """Fast interior least squares with an NNLS fallback on the boundary."""
    gram = x @ x.T
    b = x @ y
    try:
        v = np.linalg.solve(gram + np.eye(len(b)) * 1.0e-12, b)
    except np.linalg.LinAlgError:
        v = np.full(len(b), -1.0)
    if v.min() < 0:
        v = nnls(x.T, y)[0]
    return v


def deviance(y, mean, counts):
    """Twice the log likelihood ratio against the saturated Poisson model."""
    signal = np.maximum(mean, 0.05 / counts)
    ratio = np.log(np.maximum(y, 1.0e-30) / signal)
    return float(2 * counts * (np.sum(signal - y) + np.dot(y, ratio)))


@dataclass
class Fit:
    rows: tuple
    shape: Shape
    amplitudes: np.ndarray
    mean: np.ndarray
    background: np.ndarray
    dev: float
    energy: float
    drop: np.ndarray
    active: bool


class Scan:
    """One observation with a cache of sub-grid Bragg positions, no label access."""

    def __init__(self, y, db, margin=0.0, *, count_scale=None):
        self.y = np.asarray(y, dtype=float)
        if self.y.shape != (8501,) or not np.all(np.isfinite(self.y)) or self.y.min() < 0:
            raise ValueError("invalid measurement")
        self.db = db
        self.margin = margin
        self.counts = estimate_counts(self.y) if count_scale is None else float(count_scale)
        if not np.isfinite(self.counts) or self.counts <= 0:
            raise ValueError("invalid count scale")
        self.peaks = {}
        self.env = gaussian_filter1d(self.y, 2.0)
        self.low = gaussian_filter1d(self.y, 0.74)[::2]
        min_var = max(0.001, 1 / self.counts)
        self.var = self.env + min_var
        self.full = Background(1.0 / self.var)
        self.whiten = self.full.project(self.y)
        self.energy = float(self.whiten @ self.whiten)

    def bragg(self, row):
        if row not in self.peaks:
            self.peaks[row] = lines(self.db, row, self.margin)
        return self.peaks[row]

    def design(self, rows, shape, step=0.01):
        return np.stack([render(self.bragg(r), shape, step) for r in rows])

    def linear(self, rows, shape):
        design = self.full.project(self.design(rows, shape))
        coef = positive(design, self.whiten)
        return float(np.dot(design @ self.whiten, coef))

    def refine(self, rows, shape, broad=False):
        """Refine a shared instrumental FWHM, without changing any crystal."""
        lo, hi = (0.030, 0.17) if shape.split else (0.070, 0.41)
        if not broad:
            lo, hi = max(lo, 0.68 * shape.width), min(hi, 1.40 * shape.width)
        result = minimize_scalar(
            lambda width: -self.linear(rows, shape._replace(width=float(width))),
            bounds=(lo, hi),
            method="bounded",
            options={"xatol": 0.00025, "maxiter": 13},
        )
        return shape._replace(width=float(result.x))

    def fit(self, rows, shape, repeats=2):
        """Profile out background and amplitudes, reweight using fitted counts."""
        design = self.design(rows, shape)
        scale = np.maximum(design.max(axis=1), 1e-12)
        design /= scale[:, None]
        obj = self.full
        y = self.whiten
        signal = self.var
        for it in range(repeats + 1):
            if it:
                # Cap Fisher weights at a fraction of one expected count. The
                # small variance floor prevents outliers dominating in empty bins.
                obj = Background(1.0 / np.maximum(signal, max(0.25 / self.counts, 1e-5)))
                y = obj.project(self.y)
            x = obj.project(design)
            coef = positive(x, y)
            phases = coef @ design
            bg = np.maximum(obj.baseline(self.y - phases), 0.05 / self.counts)
            signal = bg + phases
        norm = (signal - self.y) * self.full.root
        # Conditional loss increase on removing a column and refitting all
        # other coefficients in the final local quadratic approximation.
        inv = np.linalg.inv(x @ x.T + np.eye(len(rows)) * 1e-9)
        drop = coef**2 * self.counts / np.maximum(np.diag(inv), 1e-12)
        return Fit(
            rows,
            shape,
            coef,
            signal,
            bg,
            deviance(self.y, signal, self.counts),
            float((norm @ norm) / max(self.energy, 1e-12)),
            drop,
            bool(coef.min() > 1e-6),
        )
