"""Propose new cubic decorations and lattice constants from a residual.

Uses the generic AFLOW prototype collection bundled with pymatgen. No structure
labels, sample metadata or lists from the PXRD benchmark enter the library.
"""

import copy
from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations

import numpy as np
import pxrd_cpu
import spglib
from pymatgen.core.molecule_structure_comparator import CovalentRadius
from scipy.optimize import minimize_scalar
from scipy.signal import fftconvolve, find_peaks

from pxrd.common import WAVELENGTH
from pxrd.library import SYMBOL
from pxrd.refit.profile import kernel
from pxrd.refit.spectral import WAVES
from pxrd.refit.strain import Conditional


@dataclass(frozen=True)
class Motif:
    identifier: str
    fractional: np.ndarray
    sites: np.ndarray
    separations: np.ndarray

    @property
    def size(self):
        return len(self.sites)

    @property
    def arity(self):
        return int(self.sites.max()) + 1


@dataclass(frozen=True)
class Model:
    motif: Motif
    z: tuple

    def vectors(self, a):
        numbers = np.asarray(self.z, dtype="u1")[self.motif.sites]
        cell = np.eye(3, dtype="<f8") * a
        return numbers.tobytes(), self.motif.fractional.tobytes(), cell.tobytes()

    def pattern(self, a):
        return pxrd_cpu.bragg(*self.vectors(a), 0.0)

    def lengths(self):
        n = self.motif.size
        radii = np.array([CovalentRadius.radius.get(SYMBOL[i], 1.35) for i in self.z])
        distance = 0.63 * (radii[:, None] + radii) / self.motif.separations
        return max(2.0, (3.5 * n) ** (1 / 3), distance.max()), min(16.0, (80 * n) ** (1 / 3))


def separations(fractional, sites):
    """Minimum periodic distance in units of the conventional cubic edge."""
    d = fractional[:, None] - fractional
    radius = np.linalg.norm(d - np.rint(d), axis=2)
    np.fill_diagonal(radius, 1.0)
    n = int(sites.max()) + 1
    result = np.ones((n, n))
    np.minimum.at(result, (sites[:, None], sites), radius)
    return result


@lru_cache(maxsize=1)
def library():
    from pymatgen.analysis.prototypes._data import AFLOW_PROTOTYPE_LIBRARY

    motifs = []
    for item in AFLOW_PROTOTYPE_LIBRARY:
        code = item["tags"]["aflow"]
        pearson = code.split("_")[1]
        if not pearson.startswith("c") or int(pearson[2:]) > 64:
            continue
        structure = item["snl"].structure
        if not structure.is_ordered:
            continue
        primitive = (structure.lattice.matrix, structure.frac_coords, structure.atomic_numbers)
        standard = spglib.standardize_cell(
            primitive, to_primitive=False, no_idealize=False, symprec=0.02
        )
        if standard is None:
            continue
        cell, xyz, numbers = standard
        a = np.abs(np.linalg.det(cell)) ** (1 / 3)
        if not np.allclose(cell @ cell.T, np.eye(3) * a * a, rtol=1e-6, atol=1e-6):
            continue
        _, sites = np.unique(numbers, return_inverse=True)
        f = np.ascontiguousarray(xyz % 1, dtype="<f8")
        motif = Motif(code, f, sites, separations(f, sites))
        if motif.arity <= 4 and np.min(motif.separations) > 0:
            motifs.append(motif)
    return motifs


def decorate(elements):
    numbers = tuple(sorted(SYMBOL.index(s) for s in elements))
    for motif in library():
        if motif.arity == len(numbers):
            for choice in permutations(numbers):
                yield Model(motif, choice)


def filter_signal(co, *, limit=10):
    """Evaluate the matched-filter response at nominal Bragg positions."""
    theta = np.linspace(5.0, 90.0, 8501)
    h = co.shape
    w = co.scan.full.root
    blurred = fftconvolve(
        np.stack([co.resid * w, co.resid / w]),
        kernel(h.width, h.eta, 0.01)[None, 0, :],
        mode="same",
        axes=1,
    )
    if h.split:
        fraction = getattr(h, "alpha", 2 / 3)
        first, second = WAVES if hasattr(h, "alpha") else (1.54060, 1.54440)
        y = np.zeros_like(blurred)
        for lam, mass in ((first, fraction), (second, 1.0 - fraction)):
            x = 2 * np.degrees(np.arcsin(np.sin(np.radians(theta / 2)) * lam / WAVELENGTH))
            for a, b in zip(y, blurred):
                a += mass * np.interp(x, theta, b, left=0, right=0)
    else:
        y = blurred
    ix = set()
    for row in y:
        hits, _ = find_peaks(
            row, height=max(0.0, row.max() * 0.015), distance=max(3, round(h.width * 90))
        )
        ix.update(hits[np.argsort(-row[hits], kind="stable")[:limit]])
    peaks = theta[sorted(ix)]
    return peaks, y, w**2


def screen(model, probe):
    """Index observed peaks against the strongest low-index powder rings."""
    theta, filt, var = probe
    lo, hi = model.lengths()
    if not len(theta) or hi <= lo:
        return []
    # A large reference cell supplies all required h^2+k^2+l^2 values.
    ref = model.pattern(hi)
    if not len(ref):
        return []
    n = np.rint((2 * hi / WAVELENGTH * np.sin(np.radians(ref[:, 0] / 2))) ** 2)
    if np.min(n) < 1:
        return []
    strength = ref[:, 1]
    d = WAVELENGTH / 2 / np.sin(np.radians(theta / 2))
    line = np.argsort(-strength, kind="stable")[:8]
    a = (np.sqrt(n[line, None]) * d).ravel()
    a = np.unique(a[(a > lo) & (a < hi)].round(6))
    if not len(a):
        return []
    ratios = WAVELENGTH * 0.5 * np.sqrt(n)[None, :] / a[:, None]
    angles = 2 * np.degrees(np.arcsin(np.minimum(0.80, ratios)))
    ix = np.rint((angles - 5) * 100).astype(int)
    mask = (ix >= 0) & (ix <= 8500)
    ix = np.clip(ix, 0, 8500)
    signal = mask * strength
    out = []
    for y, noise in zip(filt, [var, np.ones_like(var)]):
        norm = np.sqrt(np.sum(noise[ix] * signal**2, axis=1))
        merit = np.sum(y[ix] * signal, axis=1) / np.maximum(1e-20, norm)
        out.append(
            [
                (float(merit[j]), float(a[j]))
                for j in np.argsort(-merit, kind="stable")[:3]
                if merit[j] > 0
            ]
        )
    return out


def proposals(co, elements, limit=14):
    if not 1 <= len(elements) <= 4:
        return []
    probe = filter_signal(co)
    bank = [[], []]
    for model in decorate(elements):
        for output, scores in zip(bank, screen(model, probe)):
            output.extend((score, a, model) for score, a in scores)
    keep = {}
    for items in bank:
        for _, a, m in sorted(items, key=lambda item: -item[0])[:limit]:
            keep.setdefault((m.motif.identifier, m.z, round(300 * a)), (m, a))
    return list(keep.values())


def align(co, model, a):
    peaks = model.pattern(a)
    if not len(peaks):
        return None
    lo, hi = model.lengths()
    span = np.clip(co.shape.width / 30, 0.0015, 0.009)
    solution = minimize_scalar(
        lambda shift: -co.gain(peaks, shift),
        method="bounded",
        bounds=(max(-span, lo / a - 1), min(span, hi / a - 1)),
        options={"maxiter": 13, "xatol": 2.0e-6},
    )
    a *= 1 + solution.x
    refined = model.pattern(a)
    if not len(refined):
        return None
    return co.gain(refined, 0.0), model, a, refined


def search(scan, parents, shape, elements, limit=14):
    """Return the best newly indexed structure and a simultaneous profile fit."""
    co = Conditional(scan, parents, shape)
    trials = [r for m, a in proposals(co, elements, limit) if (r := align(co, m, a)) is not None]
    best = None
    for _, model, a, peaks in sorted(trials, key=lambda t: -t[0])[:5]:
        view = copy.copy(scan)
        view.peaks = {**scan.peaks, -1: peaks}
        rows = tuple(sorted([*parents, -1]))
        h = view.refine(rows, shape)
        output = view.fit(rows, h)
        if output.active and (best is None or output.dev < best[0].dev):
            best = output, model, a
    return best
