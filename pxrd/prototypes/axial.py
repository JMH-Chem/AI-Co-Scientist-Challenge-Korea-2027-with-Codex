"""Index tetragonal and hexagonal settings from pairs of observed powder rings.

An ideal axial cell has 1/d² = A/a² + C/c². The coefficients can be obtained
from the directions and multiplicities of reflections of a single template.
"""

import copy
from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations

import numpy as np
import pxrd_cpu
import spglib
from pymatgen.core.molecule_structure_comparator import CovalentRadius

from pxrd.common import WAVELENGTH
from pxrd.library import SYMBOL
from pxrd.prototypes.cubic import filter_signal
from pxrd.refit.metric import Metric, optimize
from pxrd.refit.strain import Conditional

BASIS = np.stack([np.eye(3), np.diag([1.0, 1.0, -2.0]) / np.sqrt(6)])


@dataclass(frozen=True)
class Pattern:
    identifier: str
    cell: np.ndarray
    fractional: np.ndarray
    sites: np.ndarray
    size: int
    arity: int
    ratio: float
    geometry: float


@dataclass(frozen=True)
class Axial:
    motif: Pattern
    z: tuple

    def vectors(self, lengths):
        a, c = lengths
        cell = self.motif.cell * np.array([a, a, c])[:, None]
        numbers = np.asarray(self.z, dtype="u1")[self.motif.sites]
        return numbers.tobytes(), self.motif.fractional.tobytes(), cell.astype("<f8").tobytes()

    def example(self):
        radii = np.array([CovalentRadius.radius.get(SYMBOL[z], 1.35) for z in self.z])
        # The initial radius estimate is used solely to generate ring indices.
        volume = np.clip(6.5 * (radii[self.motif.sites] ** 3).mean(), 8, 52) * self.motif.size
        a = (volume / (self.motif.geometry * self.motif.ratio)) ** (1 / 3)
        return float(a), float(a * self.motif.ratio)

    def reflections(self, lengths):
        return pxrd_cpu.reciprocal(*self.vectors(lengths))

    def powder(self, lengths):
        return pxrd_cpu.bragg(*self.vectors(lengths), 0.0)


@lru_cache(maxsize=1)
def library():
    from pymatgen.analysis.prototypes._data import AFLOW_PROTOTYPE_LIBRARY

    bank = []
    for item in AFLOW_PROTOTYPE_LIBRARY:
        code = item["tags"]["aflow"]
        if code.split("_")[1][0] not in ("h", "t"):
            continue
        s = item["snl"].structure
        if not s.is_ordered:
            continue
        original = s.lattice.matrix, s.frac_coords, s.atomic_numbers
        result = spglib.standardize_cell(original, to_primitive=False, symprec=0.02)
        if result is None:
            continue
        lattice, frac, z = result
        keys, sites = np.unique(z, return_inverse=True)
        if len(z) > 64 or len(keys) > 4:
            continue
        a, b, c = np.linalg.norm(lattice, axis=1)
        cell = lattice / np.array([a, b, c])[:, None]
        gram = cell @ cell.T
        if not (np.isclose(a, b) and np.allclose(gram[2], [0, 0, 1])):
            continue
        # Rotate the unique c axis onto z without changing fractional positions.
        geometry = np.sqrt(1.0 - gram[0, 1] ** 2)
        if not (np.isclose(geometry, 1) or np.isclose(geometry, np.sqrt(0.75))):
            continue
        basis = np.array([[1, 0, 0], [gram[0, 1], geometry, 0], [0, 0, 1]])
        f = np.ascontiguousarray(frac % 1, dtype="<f8")
        bank.append(
            Pattern(code, basis, f, sites, len(z), len(keys), float(c / a), float(geometry))
        )
    return bank


def decorate(elements):
    numbers = tuple(sorted(SYMBOL.index(s) for s in elements))
    for motif in library():
        if motif.arity == len(numbers):
            for selected in permutations(numbers):
                yield Axial(motif, selected)


def rings(model):
    """Return the strongest families of powder planes, grouping equal A and C."""
    lengths = np.multiply(model.example(), 1.21)
    a, c = lengths
    raw = model.reflections(lengths)
    if not len(raw):
        return np.empty((0, 3))
    q = (2 / WAVELENGTH * np.sin(np.radians(raw[:, 0] * 0.5))) ** 2
    # 3*A is integral for both the tetragonal and 120 degree hexagonal bases.
    basal = np.rint(3 * a**2 * q * (1 - raw[:, 4] ** 2)).astype(int)
    axial = np.rint(c**2 * q * raw[:, 4] ** 2).astype(int)
    width = axial.max() + 1
    key = basal * width + axial
    codes, index = np.unique(key, return_inverse=True)
    intensity = np.bincount(index, weights=raw[:, 1])
    selected = np.argsort(-intensity, kind="stable")[:44]
    data = np.column_stack([(codes // width) / 3.0, codes % width, intensity])
    return data[selected]


def lengths(q, ring, model):
    """Two line indices and two observations determine both inverse squares."""
    if len(q) < 2 or len(ring) < 2:
        return np.empty((0, 2))
    m, n = np.triu_indices(min(9, len(ring)), 1)
    u, v = ring[m, :2], ring[n, :2]
    determinant = u[:, 0] * v[:, 1] - u[:, 1] * v[:, 0]
    good = np.abs(determinant) > 0.08 * np.linalg.norm(u, axis=1) * np.linalg.norm(v, axis=1)
    if not good.any():
        return np.empty((0, 2))
    idx = np.flatnonzero(good)
    i, j = np.where(~np.eye(len(q), dtype=bool))
    inverse = np.stack([v[idx, 1], -u[idx, 1], -v[idx, 0], u[idx, 0]], axis=1)
    inverse /= determinant[idx, None]
    x = inverse.reshape(-1, 2, 2) @ np.stack([q[i], q[j]])
    x = x.transpose(0, 2, 1).reshape(-1, 2)
    x = x[(x > 1 / 28**2).all(axis=1) & (x < 1 / 1.8**2).all(axis=1)]
    a, c = 1 / np.sqrt(x.T)
    ratio = c / a / model.motif.ratio
    volume = a * a * c * model.motif.geometry / model.motif.size
    valid = (ratio > 0.57) & (ratio < 1.76) & (volume > 4) & (volume < 70)
    return np.column_stack([a[valid], c[valid]])


def merit(probe, hypothesis, ring):
    if not len(hypothesis):
        return np.empty((0, 2))
    _, sig, noise = probe
    q = (hypothesis**-2) @ ring[:, :2].T
    angle = 2 * np.degrees(np.arcsin(np.minimum(0.8, WAVELENGTH / 2 * np.sqrt(q))))
    index = np.rint((angle - 5) * 100).astype(int)
    mask = (index >= 0) & (index <= 8500)
    index = np.clip(index, 0, 8500)
    strength = ring[:, 2] * mask
    denom = np.stack(
        [np.sum(noise[index] * strength**2, axis=1), np.sum(strength**2, axis=1)], axis=1
    )
    score = np.stack([np.sum(s[index] * strength, axis=1) for s in sig], axis=1)
    return score / np.sqrt(np.maximum(denom, 1e-30))


def proposals(co, elements, limit=10):
    if not 1 <= len(elements) <= 4:
        return []
    probe = filter_signal(co)
    peaks, filt, _ = probe
    if len(peaks) < 2:
        return []
    signal = filt[:, np.rint((peaks - 5) * 100).astype(int)]
    strength = signal / np.maximum(1e-16, signal.max(axis=1, keepdims=True))
    peaks = peaks[np.argsort(-strength.max(axis=0), kind="stable")[:12]]
    q = (2 / WAVELENGTH * np.sin(np.radians(peaks / 2))) ** 2
    stacks = [[], []]
    for model in decorate(elements):
        ring = rings(model)
        guesses = lengths(q, ring, model)
        score = merit(probe, guesses, ring)
        for stack, column in zip(stacks, score.T):
            for ix in np.argsort(-column, kind="stable")[:3]:
                if column[ix] > 0:
                    stack.append((column[ix], model, tuple(guesses[ix].tolist())))
    keep = {}
    for stack in stacks:
        n = 0
        seen = set()
        for _, model, p in sorted(stack, key=lambda item: -item[0]):
            tag = model.motif.identifier, model.z, tuple(round(500 * np.log(v)) for v in p)
            if tag not in seen:
                seen.add(tag)
                keep.setdefault(tag, (model, p))
                n += 1
            if n >= limit:
                break
    return list(keep.values())


def plausible(model, lengths):
    """Reject pathologically short interatomic separations in the generated cell."""
    z, frac, raw = model.vectors(lengths)
    d = np.frombuffer(frac, "<f8").reshape(-1, 3)
    cell = np.frombuffer(raw, "<f8").reshape(3, 3)
    radii = np.array([CovalentRadius.radius.get(SYMBOL[k], 1.35) for k in z])
    pair = d[:, None] - d
    pair -= np.rint(pair)
    distance = radii[:, None] + radii
    edge = min(lengths)
    for i, j in (
        [(0, 0)] if model.motif.geometry > 0.99 else [(0, 0), (1, 0), (-1, 0), (0, 1), (0, -1)]
    ):
        sep = np.linalg.norm((pair + [i, j, 0]) @ cell, axis=2)
        if not i and not j:
            np.fill_diagonal(sep, edge)
        if np.any(sep < 0.58 * distance):
            return False
    return True


def align(co, model, initial):
    raw = model.reflections(initial)
    if not len(raw) or not plausible(model, initial):
        return None
    metric = Metric(raw, BASIS)
    params = optimize(co, metric, 0.0, steps=(0, 2, 4))
    strain = np.diag(np.einsum("kij,k->ij", BASIS, params))
    lengths = tuple((np.array(initial) / np.sqrt(1 + strain[[0, 2]])).tolist())
    peaks = model.powder(lengths)
    if not len(peaks) or not plausible(model, lengths):
        return None
    return co.gain(peaks, 0), model, lengths, peaks


def search(scan, parents, shape, elements, limit=10):
    co = Conditional(scan, parents, shape)
    trials = [v for m, p in proposals(co, elements, limit) if (v := align(co, m, p)) is not None]
    best = None
    for _, model, lengths, peaks in sorted(trials, key=lambda x: -x[0])[:5]:
        view = copy.copy(scan)
        view.peaks = {**scan.peaks, -1: peaks}
        rows = tuple(sorted((*parents, -1)))
        fitted = view.fit(rows, view.refine(rows, shape))
        if fitted.active and (best is None or fitted.dev < best[0].dev):
            best = fitted, model, lengths
    return best
