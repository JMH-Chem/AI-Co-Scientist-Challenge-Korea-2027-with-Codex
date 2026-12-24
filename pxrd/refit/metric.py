"""Fit the reciprocal metric of a candidate under its crystal symmetry.

The six Cartesian tensor entries are projected onto the invariant subspace
of the point group. Fractional coordinates and the delivered CIF stay fixed.
"""

import copy
from functools import lru_cache

import numpy as np
import pxrd_cpu
import spglib

from pxrd.refit.fit import normalized
from pxrd.refit.lines import inputs
from pxrd.refit.profile import render
from pxrd.refit.spectral import doublet, mixture


def invariant_basis(cell, rotations):
    """Identity plus an orthonormal basis of traceless allowed metric changes."""
    cell = np.asarray(cell, float)
    rotations = np.unique(np.asarray(rotations), axis=0)
    if len(rotations) == 0 or rotations.shape[1:] != (3, 3):
        raise ValueError("expected 3D point-group operations")
    # Row lattice, column fractional coordinates. Project slightly imperfect
    # Cartesian operators to O(3) before averaging symmetric strain tensors.
    raw = cell.T @ rotations @ np.linalg.inv(cell.T)
    u, _, vt = np.linalg.svd(raw)
    ortho = u @ vt
    tensors = []
    for i in range(3):
        for j in range(i, 3):
            a = np.zeros((3, 3))
            a[i, j] = a[j, i] = 1
            mean = np.mean(ortho @ a @ ortho.transpose(0, 2, 1), axis=0)
            tensors.append(mean - np.eye(3) * np.trace(mean) / 3)
    _, s, v = np.linalg.svd(np.reshape(tensors, (-1, 9)), full_matrices=False)
    return np.concatenate([np.eye(3)[None], v[s > 0.1].reshape(-1, 3, 3)])


class Metric:
    """Offset of the reciprocal metric in a Cartesian orthonormal frame."""

    def __init__(self, lines, basis):
        self.basis = basis
        self.peaks = np.ascontiguousarray(lines[:, :2])
        self.sine = np.sin(np.radians(self.peaks[:, 0] / 2))
        directions = lines[:, 2:5]
        self.projection = np.einsum("ni,kij,nj->nk", directions, basis, directions)

    def start(self, epsilon):
        p = np.zeros(len(self.basis))
        p[0] = (1 + epsilon) ** -2 - 1
        return p

    def values(self, p):
        q = self.peaks.copy()
        q[:, 0] = 2 * np.degrees(np.arcsin(self.sine * np.sqrt(1 + self.projection @ p)))
        return q

    def principal(self, p):
        eigen = np.linalg.eigvalsh(np.einsum("kij,k->ij", self.basis, p))
        return np.reciprocal(np.sqrt(1 + eigen)) - 1


@lru_cache(maxsize=256)
def load_metric(db, row):
    z, f, c = inputs(db, row)
    cell = np.frombuffer(c, "<f8").reshape(3, 3)
    frac = np.frombuffer(f, "<f8").reshape(-1, 3)
    dataset = spglib.get_symmetry((cell, frac, np.frombuffer(z, "u1")), symprec=0.10)
    basis = invariant_basis(cell, dataset["rotations"] if dataset else [np.eye(3)])
    if len(basis) == 1:
        return None
    return Metric(pxrd_cpu.reciprocal(z, f, c), basis)


def calculated(peaks, shape):
    if shape.split and hasattr(shape, "alpha"):
        return mixture(doublet(peaks, shape), shape.alpha)
    return render(peaks, shape)


def project(conditional, curves):
    y = conditional.scan.full.project(curves)
    q = conditional.q
    if q is not None:
        y -= (y @ q) @ q.T
    return y


def regularization(p):
    return (p[0] / 0.030) ** 2 + np.sum((p[1:] / 0.016) ** 2)


def optimize(conditional, metric, epsilon, steps=(4, 4, 6)):
    """Damped Gauss-Newton profile alignment from broad to measured line width."""
    if not abs(epsilon) < 0.05:
        raise ValueError("initial scale must lie inside the bounded search")
    start = metric.start(epsilon)
    p = start.copy()
    if len(p) < 2:
        return p
    b = conditional.resid
    counts = conditional.scan.counts
    nominal = conditional.shape
    precision = np.r_[1 / 0.030**2, np.full(len(p) - 1, 1 / 0.016**2)]
    best, quality = p, -np.inf
    for factor, iterations in zip((3.2, 1.7, 1.0), steps):
        width = min(0.55, nominal.width * factor)
        shape = nominal._replace(width=width)
        best_local, merit = p, -np.inf
        for turn in range(iterations + 1):
            peaks = metric.values(p)
            raw = calculated(peaks, shape)
            col = project(conditional, raw)
            scale = max(0.0, float(col @ b)) / max(1e-10, float(col @ col))
            gain = counts * (2 * scale * (col @ b) - scale**2 * (col @ col)) - regularization(p)
            if gain > merit:
                best_local, merit = p, gain
            if turn == iterations or scale <= 0:
                break
            # At fixed integrated intensity d(2 theta)/dM = tan(theta)
            # times the dyad of the unit reciprocal vector divided by n.M.n.
            x = np.radians(peaks[:, 0] / 2)
            derivative = np.degrees(np.tan(x)) / (1.0 + metric.projection @ p)
            moves = metric.projection * derivative[:, None]
            basis = []
            step = 1e-5
            for diff in moves.T:
                shifted = peaks.copy()
                shifted[:, 0] += diff * step
                right = calculated(shifted, shape)
                shifted[:, 0] -= 2 * diff * step
                left = calculated(shifted, shape)
                basis.append((right - left) / (2 * step))
            jac = project(conditional, basis) * scale
            # Release the nonnegative phase amplitude at each local linearization.
            unit = normalized(col)
            jac -= (jac @ unit)[:, None] * unit
            gram = counts * (jac @ jac.T)
            drift = counts * (jac @ (b - scale * col)) - precision * p
            delta = np.linalg.solve(gram + np.diag(precision + 0.025 * np.diag(gram)), drift)
            if np.linalg.norm(delta) < 1e-6:
                break
            # Return towards the best local point if the previous step overshot.
            if gain < merit - 1:
                p = 0.5 * (p + best_local)
                continue
            delta *= min(1.0, 0.022 / np.linalg.norm(delta))
            p = p + delta
            while np.max(abs(metric.principal(p))) > 0.05:
                p = 0.5 * (p + best_local)
        p = best_local
        for guess in (start, p):
            x = normalized(project(conditional, calculated(metric.values(guess), nominal)))
            score = counts * max(0.0, float(x @ b)) ** 2 - regularization(guess)
            if score > quality:
                quality, best = score, guess
    return best


def fit(conditional, row, model, params):
    scan = copy.copy(conditional.scan)
    scan.peaks = {**scan.peaks, row: model.values(params)}
    rows = tuple(sorted((*conditional.parents, row)))
    shape = scan.refine(rows, conditional.shape)
    return scan.fit(rows, shape)
