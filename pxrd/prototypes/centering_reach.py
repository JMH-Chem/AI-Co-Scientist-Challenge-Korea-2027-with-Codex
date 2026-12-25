"""Measure supplementary centering-based metrics on the pinned tuning cases."""

from pathlib import Path

import numpy as np
import pxrd_rings
from pymatgen.core import Structure

from pxrd.prototypes import cells, centering, metric_reach, motif_reach, ortho, variants
from pxrd.prototypes.cubic import filter_signal


def close(metrics, edges):
    return bool(np.any(np.max(np.abs(metrics[:, :3] / edges - 1), axis=1) <= 0.01))


def record(stats, initial, extra, previous, ordinary, centered):
    stats["old_cell"] += int(initial)
    stats["extra_cell"] += int(extra)
    stats["new_cell"] += int(extra and not initial)
    stats["old_basis"] += int(ordinary)
    stats["extra_basis"] += int(centered)
    stats["new_basis"] += int(centered and not ordinary)
    stats["old_other"] += int(ordinary and not previous)
    stats["new_other"] += int(centered and not ordinary and not previous)
    stats["already"] += int(previous)


class Comparison:
    def __init__(self):
        self.families = None

    def __call__(self, co, model, tag, edges, target, stats):
        if tag != "ortho":
            return
        if self.families is None:
            ortho.initialize(Path("alex.json"))
            sources = (ortho, variants.libraries(Path("variants.json"))[1])
            self.families = (sources, centering.libraries(sources))
        support = frozenset(model["elements"])
        peaks, signal, _ = filter_signal(co)
        obs = cells.observations(peaks, signal, co.shape.width)
        standard = pxrd_rings.index_ortho(obs, ortho.LIMIT)
        expanded = centering.indexed(obs, ortho.LIMIT)
        guesses = [
            [trial for f in group for trial in f.proposals(co, support, f.library)]
            for group in self.families
        ]
        # Only the checks below can use target cell lengths or the hidden crystal.
        previous = motif_reach.MATCHER.fit(target, Structure.from_str(model["cif"], fmt="cif"))
        hits = [
            any(motif_reach.match(target, m, c) and m.plausible(c) for m, c in options)
            for options in guesses
        ]
        record(stats, close(standard, edges), close(expanded, edges), previous, *hits)


if __name__ == "__main__":
    metric_reach.main(Comparison())
