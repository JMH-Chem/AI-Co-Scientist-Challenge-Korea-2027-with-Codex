"""Recover nearby DFT cell variants by scanning isotropic lattice scales."""

import copy
from functools import lru_cache

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.signal import fftconvolve

from pxrd.common import GRID, WAVELENGTH
from pxrd.expand import segments
from pxrd.refit.fit import normalized, positive
from pxrd.refit.profile import kernel, render
from pxrd.search.beam import leaders, project_blocks

# Scale is only a nuisance parameter for evaluating a public structure.
# No lattice perturbation is written to the selected CIF.
GRID_STRAIN = np.arange(-36, 37, 1.0) / 1000


def strained(peaks, epsilon):
    if not abs(epsilon) <= 0.06:
        raise ValueError("unexpected lattice stretch")
    new = peaks.copy()
    new[:, 0] = 2 * np.degrees(np.arcsin(np.sin(np.radians(peaks[:, 0] * 0.5)) / (1 + epsilon)))
    return new


@lru_cache(maxsize=2)
def angles(split):
    waves = [(1.54060, 2 / 3), (1.54440, 1 / 3)] if split else [(WAVELENGTH, 1.0)]
    s = np.sin(np.radians(GRID * 0.5))[None, :] / (1 + GRID_STRAIN[:, None])
    return [(2 * np.degrees(np.arcsin(s * wave / WAVELENGTH)), weight) for wave, weight in waves]


def probe(residual, shape):
    """Transpose broadening once, then interpolate all 73 trial d-spacing scales."""
    response = kernel(shape.width, shape.eta, 0.02)[0]
    filtered = fftconvolve(residual, response, mode="same")
    return sum(w * np.interp(a, GRID, filtered, left=0, right=0) for a, w in angles(shape.split))


def screen(bank, ids, residual, shape, cap=20):
    if not len(ids):
        return []
    x = probe(residual, shape)
    score = segments.apply(project_blocks, bank.data, bank.spans[ids], x.T)
    # A mild Gaussian prior avoids over-representing the outermost scales.
    score *= np.exp(-0.14 * (GRID_STRAIN / 0.03) ** 2).astype("f")
    at = score.argmax(axis=1)
    best = score[np.arange(len(ids)), at]
    selected = leaders(best, cap)
    return [
        (int(ids[j]), float(GRID_STRAIN[at[j]]), float(best[j])) for j in selected if best[j] > 0
    ]


def changed_scan(scan, row, strain):
    view = copy.copy(scan)
    view.peaks = dict(scan.peaks)
    view.peaks[row] = strained(scan.bragg(row), strain)
    return view


class Conditional:
    """Project away fixed phases and background to score a single replacement."""

    def __init__(self, scan, parents, shape):
        self.scan = scan
        self.parents = parents
        self.shape = shape
        self.resid = scan.whiten
        self.q = None
        if parents:
            x = scan.full.project(scan.design(parents, shape))
            active = positive(x, self.resid) > 0
            if np.any(active):
                self.q = np.linalg.qr(x[active].T, mode="reduced")[0]
                self.resid = self.resid - self.q @ (self.q.T @ self.resid)

    def gain(self, peaks, strain):
        moved = strained(peaks, strain)
        if self.shape.split and hasattr(self.shape, "alpha"):
            from pxrd.refit.spectral import doublet, mixture

            curve = mixture(doublet(moved, self.shape), self.shape.alpha)
        else:
            curve = render(moved, self.shape)
        v = self.scan.full.project(curve)
        if self.q is not None:
            v -= self.q @ (self.q.T @ v)
        return max(0.0, float(normalized(v) @ self.resid)) ** 2

    def refine(self, row, at):
        peaks = self.scan.bragg(row)

        def loss(u):
            return -self.gain(peaks, u)

        result = minimize_scalar(
            loss,
            method="bounded",
            bounds=(at - 0.00125, at + 0.00125),
            options={"maxiter": 10, "xatol": 0.000015},
        )
        val = float(result.x)
        if -result.fun <= self.gain(peaks, 0.0):
            val = 0.0
        return self.gain(peaks, val), int(row), val

    def guesses(self, cat, ids, cap):
        y = self.resid * self.scan.full.root
        # Pair-average before reducing the measurement resolution for screening.
        t = y[::2].copy()
        t[:-1] += 0.5 * y[1::2]
        t[1:] += 0.5 * y[1::2]
        # Include the unweighted view to preserve dominant isolated peaks.
        smooth = self.scan.var[::2]
        options = {}
        for residual in (t, t * smooth):
            for r, at, score in screen(cat.bank, ids, residual, self.shape, cap=cap):
                options[r, at] = score
        return sorted((self.refine(r, at) for r, at in options), reverse=True)

    def fit(self, row, eps, refine=True):
        trial = changed_scan(self.scan, row, eps)
        rows = tuple(sorted((*self.parents, row)))
        shape = trial.refine(rows, self.shape) if refine else self.shape
        return trial.fit(rows, shape)
