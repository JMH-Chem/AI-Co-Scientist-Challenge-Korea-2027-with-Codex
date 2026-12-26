"""Search a unique-b basis with three independent lengths and the angle beta."""

import hashlib
import json
from collections import defaultdict
from itertools import permutations
from types import SimpleNamespace

import numpy as np
import pxrd_rings

from pxrd.library import SYMBOL
from pxrd.prototypes import cells, decorate, mono_sources, screen
from pxrd.prototypes.cubic import filter_signal

SIDE = 20
LIMIT = 24
MINIMUM = 8


def cell_matrix(edges):
    a, b, c, cosine = edges
    if not 2 <= min(a, b, c) <= max(a, b, c) <= 20 or not -0.82 <= cosine <= 0:
        raise ValueError("invalid monoclinic cell")
    return np.array([[a, 0, 0], [0, b, 0], [c * cosine, 0, c * np.sqrt(1 - cosine**2)]])


def factors(motif):
    """Group by |h|, |k|, |l| and sign(hl), also when beta is near 90 degrees."""
    if motif.family != "oblique":
        raise ValueError("monoclinic basis required")
    a, b, c, cosine = mono_sources.metric(motif.cell)
    size = len(motif.sites)
    cell = motif.cell * (screen.REFERENCE * size) ** (1 / 3)
    limits = np.floor(np.linalg.norm(cell, axis=1) * np.sqrt(2) / screen.WAVE + 1e-8)
    u, v, w = np.minimum(limits.astype(int), SIDE - 1)
    plane = np.mgrid[0 : u + 1, -v : v + 1, -w : w + 1].reshape(3, -1).T
    h, k, ell = plane.T
    plane = plane[(h > 0) | (k > 0) | ((k == 0) & (ell > 0))]
    q = cells.UNIT * np.sum((plane @ np.linalg.inv(cell).T) ** 2, axis=1)
    plane = plane[(q >= np.sin(np.pi / 72) ** 2) & (q <= 0.5)]
    h, k, ell = plane.T
    codes = 2 * ((h * SIDE + abs(k)) * SIDE + abs(ell)) + (h * ell < 0)
    unique, groups = np.unique(codes, return_inverse=True)
    phase = np.exp(2j * np.pi * (plane @ motif.frac.T))
    amp = [phase[:, motif.sites == i].sum(axis=1) for i in range(motif.arity)]
    # Partial structure factors by site type. Apply the metric-dependent
    # form factors and Lorentz-polarization term in rank_mono.
    moments = []
    for i, j in zip(*np.triu_indices(motif.arity)):
        real = (amp[i] * amp[j].conjugate()).real
        moments.append((1 if i == j else 2) * np.bincount(groups.ravel(), weights=real))
    weights = np.column_stack(moments)
    valid = np.max(np.abs(weights), axis=1) > 1e-12
    return (c / a, b / a, cosine, size), np.column_stack([unique[valid], weights[valid]])


def block(motifs):
    meta, raw = zip(*(factors(m) for m in motifs))
    offsets = np.cumsum([0, *map(len, raw)], dtype=np.int32)
    return cells.Block(motifs, np.array(meta), offsets, np.concatenate(raw))


def blocks(items):
    groups = defaultdict(list)
    for item in items:
        motif = decorate.from_json(item)
        groups[motif.arity].append(motif)
    return {k: block(motifs) for k, motifs in sorted(groups.items())}


def original(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != mono_sources.DIGEST:
        raise ValueError("unregistered monoclinic library")
    return json.loads(data)["models"]


def initialize(path):
    global library
    library = blocks(original(path))


def independent(path, extra, pin):
    """Give each monoclinic source its own quota, preserving TILT order."""
    from pxrd.prototypes import wyckoff

    items = wyckoff.read(extra, pin, monoclinic=True)
    return tuple(
        SimpleNamespace(proposals=proposals, library=blocks(group))
        for group in (original(path), items)
    )


def settings(results):
    """Undo the planar reduction for conventional donor settings, then try a/c exchange."""
    reduced = results[:, :4]
    a, b, c, cosine = reduced.T
    # c' = -(a + c) spans the same lattice. The determinant can be kept
    # positive by also reversing b. Try both bases because the symmetry
    # convention of a centered donor can require the longer axis.
    length = np.sqrt(a**2 + c**2 + 2 * cosine * a * c)
    other = np.column_stack([a, b, length, -(a + cosine * c) / length])
    keep = (other[:, 2] <= 20) & (other[:, 3] >= -0.82) & (other[:, 3] <= 0)
    initial = np.vstack([reduced, other[keep]])
    return np.vstack([initial, initial[:, [2, 1, 0, 3]]])


def proposals(co, elements, bank, limit=12):
    peaks, signal, noise = filter_signal(co, limit=24)
    obs = cells.observations(peaks, signal, co.shape.width)
    if len(obs) < MINIMUM or len(elements) not in bank:
        return []
    results = pxrd_rings.index_mono(obs, LIMIT)
    if not len(results):
        return []
    metrics = settings(results)
    group = bank[len(elements)]
    numbers = sorted(SYMBOL.index(s) for s in elements)
    orders = np.array(list(permutations(range(len(numbers)))), dtype=np.int32)
    values = pxrd_rings.rank_mono(
        metrics,
        False,
        group.meta,
        group.offsets,
        group.basis,
        orders,
        np.stack([screen.form(i) for i in numbers]),
        signal,
        noise,
    )
    selected = {}
    for channel in range(2):
        scores = values[:, :, channel, 0].ravel()
        for index in np.argsort(-scores, kind="stable")[:limit]:
            if scores[index] <= 0:
                break
            i, j = divmod(index, len(orders))
            trial = int(values[i, j, channel, 1])
            model = decorate.Model(group.motifs[i], tuple(numbers[t] for t in orders[j]))
            selected.setdefault((i, j, trial), (model, cell_matrix(metrics[trial])))
    return list(selected.values())
