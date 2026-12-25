"""Index orthorhombic peak triplets and screen all six axis assignments.

This is a separate generator. No axial results or development labels enter
the proposal. The library is limited to already frozen anonymous templates.
"""

import hashlib
import json
from collections import defaultdict
from itertools import permutations

import numpy as np
import pxrd_rings

from pxrd.library import SYMBOL
from pxrd.prototypes import cells, decorate, screen
from pxrd.prototypes.cubic import filter_signal

ALEX = "2cebcac0f298e13b8a5a12183eebb50dea6d8f4a8487c30ad0ba5fe1b143c081"
SIDE = 20
LIMIT = 12


def factors(motif):
    """Index separate h², k², l² families and remove the reference LP factor."""
    if motif.family != "ortho":
        raise ValueError("expected an orthorhombic motif")
    a, b, c = edges = np.linalg.norm(motif.cell, axis=1)
    if not np.allclose(motif.cell, np.diag(edges), atol=1e-7):
        raise ValueError("expected positive orthorhombic axes")
    size = len(motif.sites)
    basis = screen.partial(motif)
    hkl = np.sqrt(basis[:, :3] / cells.UNIT) * edges * (screen.REFERENCE * size) ** (1 / 3)
    if not np.allclose(hkl, hkl.round(), atol=2e-5):
        raise ValueError("invalid orthorhombic powder family")
    hkl = hkl.round()
    keep = np.max(hkl, axis=1) < SIDE
    code = hkl[keep] @ np.array([SIDE**2, SIDE, 1])
    q = basis[keep, :3].sum(axis=1)
    lp = (1 + (1 - 2 * q) ** 2) / (q * np.sqrt(1 - q))
    return (c / a, b / a, size), np.column_stack([code, basis[keep, 3:] / lp[:, None]])


def block(motifs):
    records, raw = zip(*(factors(m) for m in motifs))
    offsets = np.cumsum([0, *map(len, raw)], dtype=np.int32)
    return cells.Block(motifs, np.array(records), offsets, np.concatenate(raw))


def initialize(path):
    global library
    groups = defaultdict(list)
    names = set()
    for item, expected in [(path, ALEX), *((path.with_name(k), v) for k, v in cells.OTHER.items())]:
        data = item.read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError("orthorhombic library changed")
        for record in json.loads(data)["models"]:
            if record["family"] != "ortho":
                continue
            motif = decorate.from_json(record)
            if motif.identifier in names:
                raise ValueError("duplicate orthorhombic identifier")
            names.add(motif.identifier)
            groups[motif.arity].append(motif)
    library = {key: block(rows) for key, rows in sorted(groups.items())}


def proposals(co, elements, bank, limit=12, *, peak_limit=10, root=False, indexer=None):
    peaks, signal, noise = filter_signal(co, limit=peak_limit)
    obs = cells.observations(peaks, signal, co.shape.width)
    if len(obs) < 6 or len(elements) not in bank:
        return []
    index = pxrd_rings.index_ortho if indexer is None else indexer
    metrics = index(obs, LIMIT)
    if not len(metrics):
        return []
    axes = np.array(list(permutations(range(3))))
    lengths = metrics[:, axes].reshape(-1, 3)
    group = bank[len(elements)]
    numbers = sorted(SYMBOL.index(s) for s in elements)
    orders = np.array(list(permutations(range(len(numbers)))), dtype=np.int32)
    rank = pxrd_rings.rank_ortho_root if root else pxrd_rings.rank_ortho
    values = rank(
        lengths,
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
            selected.setdefault((i, j, trial), (model, np.diag(lengths[trial])))
    return list(selected.values())
