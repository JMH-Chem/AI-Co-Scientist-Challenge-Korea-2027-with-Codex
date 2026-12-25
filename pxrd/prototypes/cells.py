"""Index axial cells from powder positions, then rank anonymous decorations.

The peak-to-lattice step sees neither atoms nor the template bank. Its output
is a list of metric hypotheses, never a composition or a submitted structure.
"""

import hashlib
import json
from collections import defaultdict
from dataclasses import dataclass
from itertools import permutations

import numpy as np
import pxrd_rings

from pxrd.library import SYMBOL
from pxrd.prototypes import alexandria, decorate, screen
from pxrd.prototypes.cubic import filter_signal
from pxrd.refit.strain import Conditional

OTHER = {
    "anrl.json": "57111dd924f608fe0498efadf4bf7fa1b87301d66ddf64bc6dff2953c7254015",
    "ordered.json": "ebe205539e7ef27860d20ef75af3ed7a163662d3698958918f83412078297e32",
}
UNIT = (screen.WAVE / 2) ** 2
LIMIT = 24


def observations(peaks, signal, width):
    """Refine grid maxima in their strongest channel and propagate angular widths."""
    idx = np.rint((peaks - 5.0) * 100).astype(int)
    if signal.shape != (2, 8501) or np.any((idx < 1) | (idx > 8499)):
        raise ValueError("expected peaks in the interior of the scan")
    if not len(idx):
        return np.empty((0, 3))
    power = signal[:, idx] / np.maximum(signal[:, idx].max(axis=1, keepdims=True), 1e-12)
    order = np.argsort(-power.max(axis=0), kind="stable")
    trace = power.argmax(axis=0)
    chosen = []
    for i in order:
        weight = power[trace[i], i]
        if weight < 0.02:
            break
        y = signal[trace[i], idx[i] - 1 : idx[i] + 2]
        curvature = 2 * y[1] - y[0] - y[2]
        if curvature <= 0:
            continue
        offset = np.clip((y[2] - y[0]) / (2 * curvature), -0.5, 0.5)
        angle = peaks[i] + 0.01 * offset
        if any(abs(angle - a) < max(0.035, 0.75 * width) for a, _ in chosen):
            continue
        chosen.append((angle, np.sqrt(weight)))
        if len(chosen) == 24:
            break
    if not chosen:
        return np.empty((0, 3))
    angle, weight = np.array(chosen).T
    q = np.sin(np.radians(angle / 2)) ** 2
    sigma = np.radians(np.clip(width * 0.23, 0.02, 0.1)) * np.sqrt(q * (1 - q))
    return np.column_stack([q, sigma, weight])


def geometry(motif):
    if motif.family != "axial":
        raise ValueError("axial patterns required")
    a, b, c = np.linalg.norm(motif.cell, axis=1)
    unit = motif.cell / np.array([a, b, c])[:, None]
    gram = unit @ unit.T
    xy = abs(gram[0, 1])
    if not (
        np.allclose(gram[2], [0, 0, 1], atol=1e-6)
        and np.isclose(a, b)
        and np.isclose(unit[2, 2], 1)
        and (np.isclose(xy, 0, atol=1e-6) or np.isclose(xy, 0.5))
    ):
        raise ValueError("expected a square or hexagonal basal plane and a vertical c axis")
    return bool(xy > 0.25), c / a


def factors(motif):
    """Recover the integer reflection pair and strip the reference LP correction."""
    hexagonal, ratio = geometry(motif)
    size = len(motif.sites)
    a, _, c = np.linalg.norm(motif.cell, axis=1) * (screen.REFERENCE * size) ** (1 / 3)
    basis = screen.partial(motif)
    h = basis[:, 0] * a**2 / UNIT * (0.75 if hexagonal else 1)
    ell = np.sqrt(basis[:, 1] / UNIT) * c
    if not (np.allclose(h, h.round(), atol=2e-5) and np.allclose(ell, ell.round(), atol=2e-5)):
        raise ValueError("invalid axial powder family")
    h, ell = h.round(), ell.round()
    q = basis[:, :3].sum(axis=1)
    lp = (1 + (1 - 2 * q) ** 2) / (q * np.sqrt(1 - q))
    line = np.column_stack([h * 33 + ell, basis[:, 3:] / lp[:, None]])
    return (ratio, size), line[(h <= 256) & (ell <= 32)]


@dataclass
class Block:
    motifs: list
    meta: np.ndarray
    offsets: np.ndarray
    basis: np.ndarray

    @classmethod
    def build(cls, motifs):
        meta, raw = zip(*(factors(m) for m in motifs))
        offsets = np.cumsum([0, *map(len, raw)], dtype=np.int32)
        return cls(motifs, np.array(meta), offsets, np.concatenate(raw))


def initialize(path):
    global library
    doc = json.loads(path.read_bytes())
    info = doc["summary"]
    if (
        info["source"] != alexandria.SOURCE
        or info["edition"] != alexandria.EDITION
        or info["limits"] != alexandria.ALL_AXIAL
        or info["eligible"] != info["groups"]
        or len(doc["models"]) != info["eligible"]
        or any(m["family"] != "axial" for m in doc["models"])
    ):
        raise ValueError("expected the untruncated axial prototype groups")
    models = doc["models"]
    for name, expected in OTHER.items():
        data = path.with_name(name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError("other prototype library changed")
        models.extend(m for m in json.loads(data)["models"] if m["family"] == "axial")
    if len({m["identifier"] for m in models}) != len(models):
        raise ValueError("ambiguous model identifiers")
    groups = defaultdict(list)
    for row in models:
        motif = decorate.from_json(row)
        groups[motif.arity, geometry(motif)[0]].append(motif)
    library = {key: Block.build(rows) for key, rows in sorted(groups.items())}


def hypotheses(block, numbers, hexagonal, cells, signal, noise, *, root=False, limit=12):
    orders = np.asarray(list(permutations(range(len(numbers)))), dtype=np.int32)
    rank = pxrd_rings.rank_cells_root if root else pxrd_rings.rank_cells
    results = rank(
        cells,
        hexagonal,
        block.meta,
        block.offsets,
        block.basis,
        orders,
        np.stack([screen.form(z) for z in numbers]),
        signal,
        noise,
    )
    for channel in range(2):
        scores = results[:, :, channel, 0].ravel()
        for index in np.argsort(-scores, kind="stable")[:limit]:
            if scores[index] <= 0:
                break
            i, j = divmod(index, len(orders))
            a, c = cells[int(results[i, j, channel, 1])]
            motif = block.motifs[i]
            cell = motif.cell * (np.array([a, a, c]) / np.linalg.norm(motif.cell, axis=1))[:, None]
            model = decorate.Model(motif, tuple(numbers[t] for t in orders[j]))
            yield channel, scores[index], model, cell


def proposals(co, elements, bank, limit=12, *, peak_limit=10, root=False):
    peaks, signal, noise = filter_signal(co, limit=peak_limit)
    obs = observations(peaks, signal, co.shape.width)
    if len(obs) < 4:
        return []
    numbers = sorted(SYMBOL.index(s) for s in elements)
    options = [[], []]
    for hexagonal in (False, True):
        block = bank.get((len(numbers), hexagonal))
        if block is None:
            continue
        cells = pxrd_rings.index_cells(obs, hexagonal, LIMIT)[:, :2]
        if len(cells) == 0:
            continue
        for k, score, model, cell in hypotheses(
            block, numbers, hexagonal, cells, signal, noise, root=root, limit=limit
        ):
            options[k].append((score, model, cell))
    selected = {}
    for channel in options:
        for score, model, cell in sorted(channel, key=lambda item: -item[0])[:limit]:
            key = (model.motif.identifier, model.z, tuple(cell.ravel()))
            selected.setdefault(key, (model, cell))
    return list(selected.values())


def search(scan, parents, shape, elements):
    co = Conditional(scan, parents, shape)
    return decorate.refine(scan, parents, shape, co, proposals(co, elements, library))
