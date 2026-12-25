"""Additional orthogonal metrics from known lattice-translation conditions."""

from functools import partial
from types import SimpleNamespace

import numpy as np
import pxrd_centering
import pxrd_rings

from pxrd.prototypes import ortho


def distinct(rows, previous, limit):
    """Keep new triples in descending merit order after merging settings."""
    selected = []
    visited = list(previous[:, :3])
    for row in sorted(rows, key=lambda row: -row[3]):
        if any(np.all(np.abs(row[:3] - known) < 0.003 * known) for known in visited):
            continue
        selected.append(row)
        visited.append(row[:3])
        if len(selected) == limit:
            break
    return np.asarray(selected, dtype=float).reshape(-1, 6)


def indexed(obs, limit):
    previous = pxrd_rings.index_ortho(obs, limit)
    choices = [pxrd_centering.index_centered(obs, limit, center) for center in "IFABC"]
    return distinct(np.concatenate(choices), previous, limit)


def libraries(families):
    handler = partial(ortho.proposals, indexer=indexed)
    return tuple(SimpleNamespace(proposals=handler, library=f.library) for f in families)
