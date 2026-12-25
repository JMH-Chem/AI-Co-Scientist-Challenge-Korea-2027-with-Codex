"""Precompute anonymous partial structure factors to screen element assignments.

This index is only a shortlist. Rebuild candidate intensities using all sites,
the assigned element radii and the original exact search after screening.
"""

import json
from collections import defaultdict
from dataclasses import dataclass
from functools import lru_cache
from itertools import permutations

import numpy as np
import pxrd_rings

from pxrd.library import ATOMIC_SCATTERING_PARAMS, SYMBOL
from pxrd.prototypes import decorate, encyclopedia
from pxrd.prototypes.cubic import filter_signal
from pxrd.refit.strain import Conditional

REFERENCE = 36.0
WAVE = 1.54184


@lru_cache(maxsize=119)
def form(z):
    s = np.linspace(0, 0.25, 8193)
    return z - 41.78214 * s * sum(
        a * np.exp(-b * s) for a, b in ATOMIC_SCATTERING_PARAMS.get(SYMBOL[z], ())
    )


def partial(motif, volume=REFERENCE):
    """Group symmetry-related reflections before assigning any elements."""
    cell = motif.cell * (volume * len(motif.sites)) ** (1 / 3)
    limits = np.floor(np.linalg.norm(cell, axis=1) * np.sqrt(2) / WAVE + 1e-8).astype(int)
    if np.prod(2.0 * limits + 1) > 1e6:
        raise ValueError("excessive reciprocal limits")
    h, k, ell = limits
    idx = np.mgrid[0 : h + 1, -k : k + 1, -ell : ell + 1].reshape(3, -1).T
    # Only the positive member of each Friedel pair contributes.
    a, b, c = idx.T
    idx = idx[(a > 0) | (b > 0) | ((b == 0) & (c > 0))]
    coeff = (0.5 * WAVE * (idx @ np.linalg.inv(cell).T)) ** 2
    q = coeff.sum(axis=1)
    keep = (q >= np.sin(np.pi / 72) ** 2) & (q <= 0.5)
    idx, coeff = idx[keep], coeff[keep]
    if motif.dim == 1:
        coeff[:, 0] = q[keep]
        coeff[:, 1:] = 0.0
    elif motif.dim == 2:
        coeff[:, 0] += coeff[:, 1]
        coeff[:, 1] = coeff[:, 2]
        coeff[:, 2] = 0.0
    _, first, group = np.unique(np.round(coeff, 9), axis=0, return_index=True, return_inverse=True)
    ring = coeff[first]
    q = q[keep][first]
    lp = (1 + (1 - 2 * q) ** 2) / (q * np.sqrt(1 - q))
    phase = np.exp(2j * np.pi * (idx @ motif.frac.T))
    amp = np.array([phase[:, motif.sites == i].sum(axis=1) for i in range(motif.arity)])
    moments = []
    for i, j in zip(*np.triu_indices(motif.arity)):
        v = (amp[i] * amp[j].conjugate()).real
        moments.append(lp * (1 if i == j else 2) * np.bincount(group.ravel(), weights=v))
    weights = np.column_stack(moments)
    valid = np.max(np.abs(weights), axis=1) > 1e-12
    return np.ascontiguousarray(np.column_stack([ring[valid], weights[valid]]))


@dataclass
class Group:
    motifs: list
    moments: np.ndarray
    offsets: np.ndarray

    @classmethod
    def build(cls, motifs):
        blocks = [partial(m) for m in motifs]
        n = np.cumsum([0] + [len(b) for b in blocks], dtype=np.int32)
        return cls(motifs, np.vstack(blocks), n)

    def promising(self, elements, q, signal, noise, limit):
        dim = self.motifs[0].dim
        if len(q) < dim:
            return []
        orders = np.array(list(permutations(range(len(elements)))), dtype=np.int32)
        factors = np.stack([form(i) for i in elements])
        scores = pxrd_rings.screen(
            self.moments,
            self.offsets,
            orders,
            factors,
            q[: 7 if dim == 3 else 8],
            signal,
            noise,
            dim,
            REFERENCE,
        )
        selected = {}
        for channel in range(2):
            values = scores[:, :, channel].ravel()
            for index in np.argsort(-values, kind="stable")[:limit]:
                if values[index] <= 0:
                    break
                i, j = divmod(index, len(orders))
                m = self.motifs[i]
                z = tuple(elements[t] for t in orders[j])
                selected.setdefault(index, decorate.Model(m, z))
        return list(selected.values())


def prepare(motifs):
    groups = defaultdict(list)
    for m in motifs:
        groups[m.arity, m.dim].append(m)
    return {k: Group.build(v) for k, v in sorted(groups.items())}


def initialize(path, *, ordered=False, alex=False):
    global groups
    doc = json.loads(path.read_bytes())
    info = doc["summary"]
    if alex:
        from pxrd.prototypes import alexandria

        if (
            ordered
            or info["source"] != alexandria.SOURCE
            or info["edition"] != alexandria.EDITION
            or info["limits"] != alexandria.LIMITS
        ):
            raise ValueError("expected the anonymous Alexandria prototypes")
    elif ordered:
        from pxrd.prototypes import ordering

        if info["source"] != ordering.SOURCE or info["limits"] != ordering.LIMITS:
            raise ValueError("expected the anonymous ordered parent lattices")
    elif info["source"] != encyclopedia.SOURCE or info["edition"] != encyclopedia.EDITION:
        raise ValueError("expected the anonymous AFLOW encyclopedia")
    motifs = [decorate.from_json(v) for v in doc["models"]]
    if len(motifs) != info["eligible"] or len({m.identifier for m in motifs}) != len(motifs):
        raise ValueError("incomplete or ambiguous motif library")
    groups = prepare(motifs)


def search(scan, parents, shape, elements, limit=12, *, index=None):
    if index is None:
        index = groups
    co = Conditional(scan, parents, shape)
    peaks, signal, noise = filter_signal(co)
    if not len(peaks):
        return None
    at = signal[:, np.rint(100 * (peaks - 5)).astype(int)]
    strength = at / np.maximum(1e-16, at.max(axis=1, keepdims=True))
    q = np.sin(np.radians(0.5 * peaks[np.argsort(-strength.max(axis=0), kind="stable")[:11]])) ** 2
    numbers = sorted(SYMBOL.index(s) for s in elements)
    models = []
    for (arity, dim), block in index.items():
        if arity == len(elements):
            models.extend(block.promising(numbers, q, signal, noise, 12))
    options = decorate.index_models(models, q, signal, noise, limit)
    return decorate.refine(scan, parents, shape, co, options)
