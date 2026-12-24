"""Search for a missing phase by a single isostructural substitution.

Start from actual public cells outside the reserved synthetic structures.
An atom type is replaced on every site carrying it. Scale screening uses the
original sparse sticks; all final intensities use the new atomic numbers.
"""

import argparse
import copy
import hashlib
import json
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

import numpy as np
import pxrd_cpu
import spglib
from pymatgen.core import Element, Lattice
from pymatgen.core.molecule_structure_comparator import CovalentRadius
from scipy.optimize import minimize_scalar
from scipy.signal import fftconvolve

from pxrd.common import GRID, WAVELENGTH
from pxrd.expand.sparse import SparseBank
from pxrd.library import SYMBOL
from pxrd.prototypes.donors import blocked
from pxrd.refit.lines import inputs
from pxrd.refit.metric import Metric, invariant_basis, optimize
from pxrd.refit.profile import kernel
from pxrd.refit.spectral import WAVES
from pxrd.refit.strain import Conditional
from pxrd.search.beam import project_blocks

BASE = 3_983_209
STRAIN = np.arange(-75, 76, dtype=float) * 0.0015
RADIUS = np.array([CovalentRadius.radius.get(s, 1.35) for s in SYMBOL])


@lru_cache(maxsize=118)
def chemistry(i):
    element = Element.from_Z(i)
    return (
        float(element.group),
        bool(element.is_metal),
        bool(element.is_lanthanoid or element.is_actinoid),
        float(element.X),
    )


@lru_cache(maxsize=118)
def related(target):
    group, metal, inner, x = chemistry(target)
    options = []
    for other in range(1, 95):
        if other == target or SYMBOL[other] not in CovalentRadius.radius:
            continue
        g, m, f, y = chemistry(other)
        dr = abs(float(np.log(RADIUS[target] / RADIUS[other])))
        dx = abs(x - y) if np.isfinite(x + y) else 0.6
        peer = group == g and dr <= 0.53 and dx <= 0.80
        transition = m and metal and 3 <= g <= 12 and 3 <= group <= 12 and not (inner or f)
        adjacent = transition and abs(g - group) <= 2 and dx < 0.45 and dr <= 0.38
        if not (peer or (inner and f and dr <= 0.38) or adjacent):
            continue
        cost = dr / 0.13 + dx / 0.45 + 0.65 * (g != group and not (inner and f))
        options.append((cost, other))
    return tuple(sorted(options))


def replacements(elements, groups):
    """Use only donors differing from the intended support by exactly one type."""
    targets = frozenset(elements)
    for new in sorted(targets):
        used = 0
        for cost, old in related(new):
            if old in targets:
                continue
            source = tuple(sorted((targets - {new}) | {old}))
            if source in groups:
                yield groups[source], old, new, cost
                used += 1
                if used == 6:
                    break


def donor_mask(manifests, output):
    omit = [i - 1 for i in blocked(manifests) if 1 <= i <= BASE]
    mask = np.ones(BASE, dtype=bool)
    mask[omit] = False
    blob = np.packbits(mask).tobytes()
    with output.open("xb") as f:
        f.write(blob)
    print("eligible", int(mask.sum()), "sha256", hashlib.sha256(blob).hexdigest())


def initialize(path):
    global bank, codes, order, stops
    mask = np.unpackbits(np.frombuffer(path.read_bytes(), "u1"))
    if len(mask) != 8 * ((BASE + 7) // 8) or mask[BASE:].any():
        raise ValueError("invalid public mask")
    bank = SparseBank(first_rows=BASE)
    if len(bank.groups) < BASE:
        raise ValueError("missing base public database")
    labels = json.loads(Path("chemistry.json").read_text())
    codes = {tuple(code): i for i, code in enumerate(labels)}
    ids = np.flatnonzero((mask[:BASE] > 0) & (bank.spans[:BASE, 1] > 0))
    chem = bank.groups[ids]
    order = ids[np.argsort(chem, kind="stable")].astype("i")
    stops = np.r_[0, np.cumsum(np.bincount(chem, minlength=len(labels)))]


@lru_cache(maxsize=2)
def angles(split):
    q = np.sin(np.radians(GRID * 0.5))[None, :] / (1 + STRAIN[:, None])
    waves = WAVES if split else (WAVELENGTH,)
    return [2 * np.degrees(np.arcsin(q * (wave / WAVELENGTH))) for wave in waves]


def probes(co):
    y = co.resid * co.scan.full.root
    reduced = y[::2].copy()
    reduced[:-1] += y[1::2] * 0.5
    reduced[1:] += y[1::2] * 0.5
    response = kernel(co.shape.width, co.shape.eta, 0.02)[0]
    pair = np.stack([reduced, reduced * co.scan.var[::2]])
    x = fftconvolve(pair, response[None], mode="same", axes=1)
    mass = getattr(co.shape, "alpha", 2 / 3)
    weights = (mass, 1 - mass) if co.shape.split else (1.0,)
    return [
        sum(
            w * np.interp(theta, GRID, signal, left=0, right=0)
            for w, theta in zip(weights, angles(co.shape.split))
        )
        for signal in x
    ]


def screen(co, target, variants=replacements):
    choices = list(variants(target, codes))
    if not choices:
        return []
    records = [order[stops[i] : stops[i + 1]] for i, *_ in choices]
    rows = np.concatenate(records)
    if not len(rows):
        return []
    origin = np.repeat(np.arange(len(records)), list(map(len, records)))
    adjustment = np.exp(-0.045 * np.array([q[3] for q in choices]))[origin]
    penalty = np.exp(-0.1 * (STRAIN / 0.07) ** 2).astype("f")
    spans = bank.spans[rows]
    shortlist = {}
    for values, keep in zip(probes(co), (20, 12)):
        scores = project_blocks(bank.data, spans, values.T)
        scores *= penalty
        col = scores.argmax(1)
        peak = scores[np.arange(len(rows)), col] * adjustment
        for j in np.argsort(-peak, kind="stable")[:keep]:
            if peak[j] <= 0:
                break
            _, old, new, _ = choices[origin[j]]
            key = int(rows[j]), old, new
            shortlist.setdefault(key, float(STRAIN[col[j]]))
    return list(shortlist.items())


@dataclass(frozen=True)
class Substitution:
    identifier: str = "substitution"


@dataclass
class Model:
    numbers: np.ndarray
    frac: np.ndarray
    motif: Substitution = Substitution()

    @property
    def z(self):
        return tuple(map(int, np.unique(self.numbers)))

    def vectors(self, cell):
        return self.numbers.tobytes(), self.frac.tobytes(), np.asarray(cell, "<f8").tobytes()

    def plausible(self, cell):
        if not 3.5 < abs(np.linalg.det(cell)) / len(self.numbers) < 85:
            return False
        radii = RADIUS[self.numbers]
        lattice = Lattice(cell)
        nearest = lattice.get_all_distances(self.frac, self.frac)
        np.fill_diagonal(nearest, min(lattice.get_lll_reduced_lattice().abc))
        return bool((nearest >= 0.58 * (radii[:, None] + radii)).all())


def replaced(z, old, new):
    numbers = np.frombuffer(z, "u1").copy()
    if old not in numbers or new in numbers or not 1 <= new <= 118:
        raise ValueError("expected one chemical substitution")
    numbers[numbers == old] = new
    return numbers


def construct(co, spec, scale):
    row, old, new = spec
    z, f, cell = inputs(co.scan.db, row)
    if len(z) > 48:
        return None
    model = Model(
        replaced(z, old, new),
        np.frombuffer(f, "<f8").reshape(-1, 3),
        Substitution(f"substitution-{SYMBOL[old]}-{SYMBOL[new]}"),
    )
    lat = np.frombuffer(cell, "<f8").reshape(3, 3) * (1 + scale)
    peaks = pxrd_cpu.bragg(*model.vectors(lat), 0.0)
    if not len(peaks):
        return None
    return co.gain(peaks, 0), model, lat


def align(co, model, cell):
    symmetry = spglib.get_symmetry((cell, model.frac, model.numbers), symprec=0.04)
    raw = pxrd_cpu.reciprocal(*model.vectors(cell))
    if symmetry is None or not 0 < len(raw) <= 2500:
        return None
    basis = invariant_basis(cell, symmetry["rotations"])
    metric = Metric(raw, basis)
    if len(basis) > 1:
        p = optimize(co, metric, 0.0, steps=(2, 3, 4))
        eigen, rot = np.linalg.eigh(np.eye(3) + np.einsum("kij,k->ij", basis, p))
        if eigen.min() <= 0:
            return None
        updated = cell @ ((rot * eigen**-0.5) @ rot.T)
    else:
        result = minimize_scalar(
            lambda shift: -co.gain(metric.peaks, shift),
            method="bounded",
            bounds=(-0.002, 0.002),
            options={"xatol": 2e-6, "maxiter": 12},
        )
        updated = cell * (1 + result.x)
    if not model.plausible(updated):
        return None
    peaks = pxrd_cpu.bragg(*model.vectors(updated), 0.0)
    if not len(peaks):
        return None
    return co.gain(peaks, 0), model, updated.tolist(), peaks


def search(scan, parents, shape, elements):
    co = Conditional(scan, parents, shape)
    target = sorted(SYMBOL.index(s) for s in elements)
    broad = [
        t for spec, scale in screen(co, target) if (t := construct(co, spec, scale)) is not None
    ]
    return finish(scan, parents, shape, co, target, broad)


def finish(scan, parents, shape, co, target, broad):
    """Compare analogues after recomputing the structure factors for each."""
    trials = []
    for _, model, start in sorted(broad, key=lambda v: -v[0])[:10]:
        if list(model.z) != target:
            raise ValueError("chemical support changed")
        trial = align(co, model, start)
        if trial is not None:
            trials.append(trial)
    best = None
    for _, model, cell, peaks in sorted(trials, key=lambda v: -v[0])[:4]:
        view = copy.copy(scan)
        view.peaks = {**scan.peaks, -1: peaks}
        rows = tuple(sorted((*parents, -1)))
        fit = view.fit(rows, view.refine(rows, shape))
        if fit.active and (best is None or fit.dev < best[0].dev):
            best = fit, model, cell
    return best


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    p.add_argument("--exclude", nargs="+", type=Path, required=True)
    a = p.parse_args()
    donor_mask(a.exclude, a.output)
