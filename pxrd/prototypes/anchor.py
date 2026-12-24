"""Initialize anisotropic cell refinements from observed and proposed peak pairs.

Only the observed residual and the public donor cells enter this search. The
peak matches seed reciprocal tensors, not a diffraction pattern for submission.
Every surviving cell is sent through the full structure-factor calculation.
"""

from itertools import combinations

import numpy as np
import pxrd_cpu
import spglib
from scipy.signal import find_peaks

from pxrd.common import GRID
from pxrd.library import SYMBOL
from pxrd.prototypes import substitute
from pxrd.refit.lines import inputs
from pxrd.refit.metric import Metric, invariant_basis
from pxrd.refit.profile import adjoint
from pxrd.refit.strain import Conditional


def detect(co):
    """Peaks with both lines of the incident spectrum projected back to Cu Kα."""
    y = co.resid[::2].copy()
    y[:-1] += co.resid[1::2] * 0.5
    y[1:] += co.resid[1::2] * 0.5
    h = co.shape._replace(width=max(0.085, co.shape.width))
    signal = adjoint(y, h)[0]
    signal /= max(signal.max(), 1e-10)
    ix = find_peaks(signal, height=0.035, distance=max(3, round(32 * h.width)))[0]
    ix = ix[np.argsort(-signal[ix], kind="stable")[:28]]
    left, center, right = signal[ix - 1], signal[ix], signal[ix + 1]
    correction = (right - left) / np.maximum(2 * center - left - right, 1e-12) / 2
    return signal, GRID[ix] + 0.02 * correction, center


def families(metric, keep=40):
    """Combine lines only when both the angle and strain response agree."""
    key = np.round(np.column_stack((metric.peaks[:, 0], metric.projection)), 4)
    _, ix, g = np.unique(key, axis=0, return_index=True, return_inverse=True)
    mass = np.bincount(g.ravel(), weights=metric.peaks[:, 1])
    order = np.argsort(-mass, kind="stable")[:keep]
    take = ix[order]
    return metric.sine[take] ** 2, metric.projection[take], mass[order]


def seeds(q, a, angles, height):
    """Match two or three strong powder families, requiring independent constraints."""
    k = min(a.shape[1], 3)
    if k < 2 or len(q) < k or len(angles) < k:
        return np.empty((0, a.shape[1]))
    # q = sin²(theta). Each tentative match gives a.p = q_obs/q_calc - 1.
    top = min(len(q), 7)
    b = np.sin(np.radians(angles / 2))[None] ** 2 / q[:top, None] - 1
    rank = height[None] * np.exp(-0.5 * (b / 0.115) ** 2)
    idx = np.argsort(-rank, axis=1, kind="stable")[:, :6]
    sets = np.array(list(combinations(range(top), k)))
    matrix = a[sets]
    valid = np.linalg.svd(matrix, compute_uv=False)[:, -1] > 0.12
    if not valid.any():
        return np.empty((0, a.shape[1]))
    sets = sets[valid]
    inv = np.linalg.pinv(matrix[valid])
    # Batch the Cartesian product and reject repeated measured lines.
    digit = np.indices((idx.shape[1],) * k).reshape(k, -1).T
    links = idx[sets[:, None, :], digit[None]]
    good = np.all(np.diff(np.sort(links, axis=2), axis=2) > 0, axis=2)
    rhs = b[sets[:, None, :], links]
    good &= np.all(np.abs(rhs) < 0.215, axis=2)
    p = (rhs @ inv.swapaxes(1, 2))[good]
    return p[(np.abs(p[:, 0]) < 0.18) & (np.linalg.norm(p[:, 1:], axis=1) < 0.29)]


def deform(cell, tensor):
    """Convert a reciprocal quadratic form to row-oriented direct lattice vectors."""
    eigen, rotation = np.linalg.eigh(np.eye(3) + tensor)
    if not np.all(np.isfinite(eigen)) or eigen.min() <= 0:
        raise ValueError("invalid reciprocal metric")
    return cell @ ((rotation * eigen**-0.5) @ rotation.T)


def start(metric, signal, angles, height):
    q, a, intensity = families(metric)
    p = seeds(q, a, angles, height)
    if not len(p):
        return None
    ratio = (1 + p @ a.T) * q
    x = 2 * np.degrees(np.arcsin(np.sqrt(np.clip(ratio, 0, 1))))
    support = np.interp(x, GRID, signal, left=0, right=0) @ intensity
    # The screening scale often locks on a single strong line. Penalize
    # large changes gently, without forcing any line to remain fixed.
    total = support * np.exp(-6 * p[:, 0] ** 2 - 3 * np.sum(p[:, 1:] ** 2, axis=1))
    for i in np.argsort(-total, kind="stable")[:12]:
        if total[i] <= 0:
            break
        if np.max(np.abs(metric.principal(p[i]))) <= 0.115:
            return np.einsum("kij,k->ij", metric.basis, p[i])
    return None


def direct(elements, groups):
    key = tuple(sorted(elements))
    if key in groups:
        yield groups[key], None, None, 0.0


def candidates(co, target):
    """Use the same donor mask for unchanged and singly substituted public sites."""
    for variant in (direct, substitute.replacements):
        for (row, old, new), shift in substitute.screen(co, target, variant)[:14]:
            z, f, lat = inputs(co.scan.db, row)
            if len(z) > 48:
                continue
            if old is None:
                numbers = np.frombuffer(z, "u1")
                name = "anchor"
            else:
                numbers = substitute.replaced(z, old, new)
                name = f"anchor-{SYMBOL[old]}-{SYMBOL[new]}"
            model = substitute.Model(
                numbers, np.frombuffer(f, "<f8").reshape(-1, 3), substitute.Substitution(name)
            )
            cell = np.frombuffer(lat, "<f8").reshape(3, 3)
            yield model, cell * (1 + shift), cell


def search(scan, parents, shape, elements):
    co = Conditional(scan, parents, shape)
    target = sorted(SYMBOL.index(s) for s in elements)
    peaks = detect(co)
    if len(peaks[1]) < 2:
        return None
    broad = []
    for model, cell, before in candidates(co, target):
        ops = spglib.get_symmetry((cell, model.frac, model.numbers), symprec=0.04)
        if not ops:
            continue
        basis = invariant_basis(cell, ops["rotations"])
        if len(basis) < 2:
            continue
        raw = pxrd_cpu.reciprocal(*model.vectors(cell))
        if not 0 < len(raw) <= 2500:
            continue
        tensor = start(Metric(raw, basis), *peaks)
        if tensor is None:
            continue
        updated = deform(cell, tensor)
        # Bound total principal stretch, including the initial isotropic search.
        if (
            np.max(np.abs(np.linalg.svd(np.linalg.solve(before, updated), compute_uv=False) - 1))
            > 0.16
        ):
            continue
        lines = pxrd_cpu.bragg(*model.vectors(updated), 0.0)
        if len(lines):
            broad.append((co.gain(lines, 0), model, updated))
    return substitute.finish(scan, parents, shape, co, target, broad)
