"""Screen cubic public replacements with one length shared by all axes."""

import hashlib
import json
from collections import Counter

import numpy as np

from pxrd.library import SYMBOL
from pxrd.prototypes import cells, decorate, screen
from pxrd.prototypes.cubic import filter_signal

SOURCES = (
    ("alex.json", "2cebcac0f298e13b8a5a12183eebb50dea6d8f4a8487c30ad0ba5fe1b143c081", 457),
    ("anrl.json", "57111dd924f608fe0498efadf4bf7fa1b87301d66ddf64bc6dff2953c7254015", 120),
    ("ordered.json", "ebe205539e7ef27860d20ef75af3ed7a163662d3698958918f83412078297e32", 12),
)
ARITY = {1: 49, 2: 237, 3: 220, 4: 83}


def prepare(items):
    motifs = [decorate.from_json(item) for item in items]
    if len({m.identifier for m in motifs}) != len(motifs) or not motifs:
        raise ValueError("ambiguous or missing cubic motifs")
    if any(
        m.family != "cubic" or not np.allclose(m.cell, np.eye(3), rtol=0, atol=1e-8) for m in motifs
    ):
        raise ValueError("expected a unit cubic cell")
    return screen.prepare(motifs)


def initialize(path):
    global library
    if path.name != SOURCES[0][0]:
        raise ValueError("expected the frozen Alexandria file")
    items = []
    for name, sha, count in SOURCES:
        data = path.with_name(name).read_bytes()
        if hashlib.sha256(data).hexdigest() != sha:
            raise ValueError("public prototype file changed")
        part = [m for m in json.loads(data)["models"] if m["family"] == "cubic"]
        if len(part) != count:
            raise ValueError("incomplete cubic source")
        items.extend(part)
    if Counter(len(set(item["sites"])) for item in items) != ARITY:
        raise ValueError("unexpected site groups")
    library = prepare(items)


def proposals(co, elements, bank, limit=12):
    return fixed_shape(co, elements, bank, limit, minimum=1)


def fixed_shape(co, elements, bank, limit, *, minimum):
    """Vary only the common scale during initial screening and indexing."""
    block = bank.get((len(elements), 1))
    if block is None:
        return []
    peaks, signal, noise = filter_signal(co, limit=24)
    data = cells.observations(peaks, signal, co.shape.width)
    if len(data) < minimum:
        return []
    q = np.ascontiguousarray(data[:, 0])
    numbers = sorted(SYMBOL.index(s) for s in elements)
    models = block.promising(numbers, q, signal, noise, limit=36)
    return decorate.index_models(models, q, signal, noise, limit)
