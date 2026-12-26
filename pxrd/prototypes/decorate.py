"""Fit public anonymous cells using one, two or three independent ring assignments."""

import copy
import json
from dataclasses import dataclass
from itertools import permutations, product

import numpy as np
import pxrd_cpu
import pxrd_rings
from pymatgen.core.molecule_structure_comparator import CovalentRadius

from pxrd.library import SYMBOL
from pxrd.prototypes.cubic import filter_signal
from pxrd.refit.metric import Metric, optimize
from pxrd.refit.strain import Conditional

# Number of scale parameters used for screening, before local metric refinement.
DIMENSION = {"cubic": 1, "axial": 2, "ortho": 3, "oblique": 3, "triclinic": 1}
AXIAL = np.diag([1.0, 1.0, -2.0]) / np.sqrt(6)
ORTHO = np.diag([1.0, -1.0, 0.0]) / np.sqrt(2)
XZ = np.array([[0.0, 0.0, 1.0], [0.0, 0.0, 0.0], [1.0, 0.0, 0.0]]) / np.sqrt(2)
BASIS = {
    "cubic": np.eye(3)[None],
    "axial": np.stack([np.eye(3), AXIAL]),
    "ortho": np.stack([np.eye(3), AXIAL, ORTHO]),
    "oblique": np.stack([np.eye(3), AXIAL, ORTHO, XZ]),
    "triclinic": np.stack(
        [np.eye(3), AXIAL, ORTHO, XZ, np.roll(XZ, 1, (0, 1)), np.roll(XZ, 2, (0, 1))]
    ),
}
RADIUS = np.array([CovalentRadius.radius.get(s, 1.35) for s in SYMBOL])


@dataclass(frozen=True)
class Pattern:
    identifier: str
    family: str
    cell: np.ndarray
    frac: np.ndarray
    sites: np.ndarray

    @property
    def arity(self):
        return int(np.max(self.sites)) + 1

    @property
    def dim(self):
        return DIMENSION[self.family]


def from_json(item):
    motif = Pattern(
        item["identifier"],
        item["family"],
        np.array(item["cell"], dtype="<f8"),
        np.asarray(item["frac"], dtype="<f8"),
        np.asarray(item["sites"], dtype=int),
    )
    if (
        motif.family not in DIMENSION
        or motif.cell.shape != (3, 3)
        or not np.isclose(np.linalg.det(motif.cell), 1.0)
        or motif.frac.shape != (len(motif.sites), 3)
        or not np.isfinite(motif.frac).all()
        or not 1 <= len(motif.sites) <= 48
        or motif.arity > 4
        or set(motif.sites) != set(range(motif.arity))
    ):
        raise ValueError("invalid public anonymous unit cell")
    return motif


def initialize(path):
    global library
    doc = json.loads(path.read_text())
    if doc["summary"]["source"] not in ("aflow", "other") or not doc["models"]:
        raise ValueError("expected a public prototype library")
    library = [from_json(v) for v in doc["models"]]
    if len(set(m.identifier for m in library)) != len(library):
        raise ValueError("ambiguous public motif")


@dataclass(frozen=True)
class Model:
    motif: Pattern
    z: tuple

    def vectors(self, cell):
        identities = np.asarray(self.z, dtype="u1")[self.motif.sites]
        return (
            identities.tobytes(),
            self.motif.frac.tobytes(),
            np.asarray(cell, dtype="<f8").tobytes(),
        )

    def reference(self):
        radii = RADIUS[list(self.z)][self.motif.sites]
        v = np.clip(6.5 * np.mean(radii**3), 8.0, 50.0) * 1.2**3
        return self.motif.cell * (v * len(radii)) ** (1 / 3), float(v)

    def rings(self, cell):
        """Sum powder multiplicities sharing the same reciprocal coefficients."""
        raw = pxrd_cpu.reciprocal(*self.vectors(cell))
        if not len(raw):
            return np.empty((0, 4))
        q = np.sin(np.radians(0.5 * raw[:, 0])) ** 2
        coeff = q[:, None] * raw[:, 2:5] ** 2
        if self.motif.dim == 1:
            coeff[:, 0] = q
            coeff[:, 1:] = 0
        elif self.motif.dim == 2:
            coeff[:, 0] += coeff[:, 1]
            coeff[:, 1] = coeff[:, 2]
            coeff[:, 2] = 0
        # Use the exact unrounded value for each retained family.
        tag = np.ascontiguousarray(np.round(coeff, 9)).view(np.dtype((np.void, 24))).ravel()
        _, ix, alignment = np.unique(tag, return_index=True, return_inverse=True)
        intensity = np.bincount(alignment, weights=raw[:, 1])
        top = np.argsort(-intensity, kind="stable")[:44]
        key = ix[top]
        return np.column_stack([coeff[key], intensity[top] * q[key]])

    def plausible(self, cell):
        v = abs(np.linalg.det(cell)) / len(self.motif.sites)
        if not 3.5 < v < 80:
            return False
        if self.motif.family == "triclinic":
            # A short translation can require a coefficient outside {-1, 0, 1}.
            from pxrd.prototypes.contact_stats import measure

            z = np.asarray(self.z)[self.motif.sites]
            contacts = measure(z, self.motif.frac, cell)
            return contacts is not None and all(
                d >= 0.58 * (RADIUS[i] + RADIUS[j]) for (_, i, j), d in contacts.items()
            )
        r = RADIUS[list(self.z)][self.motif.sites]
        pairs = self.motif.frac[:, None] - self.motif.frac
        pairs -= np.rint(pairs)
        diameter = 0.58 * (r[:, None] + r)
        # A full nearest-image check is necessary for skew and hexagonal cells.
        offsets = [(0, 0, 0)]
        if self.motif.family == "oblique":
            offsets = list(product([-1, 0, 1], repeat=3))
        elif self.motif.family == "axial":
            offsets.extend([(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0)])
        for t in offsets:
            dist = np.linalg.norm((pairs + t) @ cell, axis=2)
            if not any(t):
                np.fill_diagonal(dist, np.min(np.linalg.norm(cell, axis=1)))
            if np.any(dist < diameter):
                return False
        return True


def models(symbols, patterns):
    elements = tuple(sorted(SYMBOL.index(s) for s in symbols))
    for motif in patterns:
        if motif.arity == len(elements):
            for z in permutations(elements):
                yield Model(motif, z)


def proposals(co, elements, patterns, limit):
    peaks, signal, noise = filter_signal(co)
    if not len(peaks):
        return []
    at = signal[:, np.rint(100 * (peaks - 5)).astype(int)]
    strength = at / np.maximum(1e-16, at.max(axis=1, keepdims=True))
    q = np.sin(np.radians(0.5 * peaks[np.argsort(-strength.max(axis=0), kind="stable")[:11]])) ** 2
    return index_models(models(elements, patterns), q, signal, noise, limit)


def index_models(candidates_to_fit, q, signal, noise, limit):
    stacks = [[], []]
    for m in candidates_to_fit:
        cell, v = m.reference()
        rings = m.rings(cell)
        d = m.motif.dim
        if len(rings) < d or len(q) < d:
            continue
        candidates = pxrd_rings.search(rings, q, signal, noise, d, v, 8 if d == 3 else 9, 1.55)
        for k, (column, score, *scales) in enumerate(candidates):
            stacks[int(column)].append((score, m, cell / np.sqrt(scales), k))
    choices = {}
    for options in stacks:
        for score, m, cell, k in sorted(options, key=lambda r: -r[0])[:limit]:
            key = (m.motif.identifier, m.z, tuple(np.round(cell.ravel(), 4)))
            choices.setdefault(key, (m, cell))
    return list(choices.values())


def align(co, model, cell):
    if not model.plausible(cell):
        return None
    raw = pxrd_cpu.reciprocal(*model.vectors(cell))
    if not len(raw):
        return None
    basis = BASIS[model.motif.family]
    metric = Metric(raw, basis)
    if len(basis) > 1:
        params = optimize(co, metric, 0.0, steps=(0, 2, 4))
        strain = np.einsum("kij,k->ij", basis, params)
        eigen, rotation = np.linalg.eigh(np.eye(3) + strain)
        revised = cell @ ((rotation * (eigen**-0.5)) @ rotation.T)
    else:
        from scipy.optimize import minimize_scalar

        span = np.clip(co.shape.width / 30, 0.0015, 0.009)
        result = minimize_scalar(
            lambda a: -co.gain(metric.peaks, a),
            bounds=(-span, span),
            method="bounded",
            options={"xatol": 2e-6, "maxiter": 13},
        )
        revised = cell * (1 + result.x)
    if not model.plausible(revised):
        return None
    peaks = pxrd_cpu.bragg(*model.vectors(revised), 0.0)
    if not len(peaks):
        return None
    return co.gain(peaks, 0), model, revised.tolist(), peaks


def search(scan, parents, shape, elements, limit=12, patterns=None):
    if patterns is None:
        patterns = library
    co = Conditional(scan, parents, shape)
    return refine(scan, parents, shape, co, proposals(co, elements, patterns, limit))


def refine(scan, parents, shape, co, options):
    trials = [v for model, cell in options if (v := align(co, model, cell)) is not None]
    best = None
    for _, model, cell, peaks in sorted(trials, key=lambda v: -v[0])[:5]:
        view = copy.copy(scan)
        view.peaks = {**scan.peaks, -1: peaks}
        rows = tuple(sorted((*parents, -1)))
        fit = view.fit(rows, view.refine(rows, shape))
        if fit.active and (best is None or fit.dev < best[0].dev):
            best = fit, model, cell
    return best
