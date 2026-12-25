"""How often does an anonymous basis reach the shortlist before refinement?

This tuning-only diagnostic deliberately has no input arguments. Its oracle
uses the hidden conventional cell only to select from ALREADY indexed cells
and to test compatibility. No observation, structure or rank is exported.
"""

from collections import Counter
from itertools import permutations
from math import gcd
from pathlib import Path

import numpy as np
import pxrd_rings
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure

from pxrd.library import SYMBOL
from pxrd.prototypes import cells, decorate, metric_reach, ortho, variants
from pxrd.prototypes.cubic import filter_signal

MATCHER = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)


def formula(values):
    counts = Counter(values)
    n = gcd(*counts.values())
    return tuple(sorted((int(key), v // n) for key, v in counts.items()))


def match(target, model, cell):
    zz = np.asarray(model.z)[model.motif.sites]
    if formula(zz) != formula(target.atomic_numbers):
        return False
    try:
        return MATCHER.fit(target, Structure(cell, zz, model.motif.frac))
    except (ValueError, ArithmeticError, RuntimeError):
        return False


def metrics(co, tag, peak_limit):
    peaks, signal, _ = filter_signal(co, limit=peak_limit)
    obs = cells.observations(peaks, signal, co.shape.width)
    if tag == "ortho":
        return pxrd_rings.index_ortho(obs, ortho.LIMIT)[:, :3]
    return pxrd_rings.index_cells(obs, tag == "hex", cells.LIMIT)[:, :2]


def axis_matches(found, edges):
    """Inspect only indexed candidates within the registered 1% interval."""
    distances = np.max(np.abs(found / edges - 1), axis=1)
    return found[distances <= 0.01]


def plausible_settings(motif, edge):
    lengths = np.linalg.norm(motif.cell, axis=1)
    shapes = permutations(edge) if len(edge) == 3 else [(edge[0], edge[0], edge[1])]
    for axes in shapes:
        scale = np.asarray(axes) / lengths
        if scale.max() > 1.65 * scale.min():
            continue
        cell = motif.cell * scale[:, None]
        if 3.8 <= np.linalg.det(cell) / len(motif.sites) <= 70:
            yield cell


def potential(target, numbers, blocks, edge):
    wanted = formula(target.atomic_numbers)
    for block in blocks:
        if block is None:
            continue
        for motif in block.motifs:
            settings = list(plausible_settings(motif, edge))
            if not settings:
                continue
            for order in permutations(numbers):
                if formula(np.asarray(order)[motif.sites]) != wanted:
                    continue
                model = decorate.Model(motif, order)
                for cell in settings:
                    if model.plausible(cell) and match(target, model, cell):
                        return True
    return False


class Reach:
    def __init__(self):
        self.libraries = None

    def __call__(self, co, model, tag, edges, target, stats):
        if self.libraries is None:
            cells.initialize(Path("axis-templates.json"))
            ortho.initialize(Path("alex.json"))
            extra = variants.libraries(Path("variants.json"))
            self.libraries = ((cells.library, extra[0].library), (ortho.library, extra[1].library))
        support = frozenset(model["elements"])
        numbers = tuple(sorted(SYMBOL.index(s) for s in support))
        arity = len(support)
        key = arity if tag == "ortho" else (arity, tag == "hex")
        libraries = self.libraries[int(tag == "ortho")]
        blocks = [lib.get(key) for lib in libraries]
        engine = ortho if tag == "ortho" else cells
        previous = MATCHER.fit(target, Structure.from_str(model["cif"], fmt="cif"))
        stats["already"] += int(previous)
        for limit in (10, 24):
            # Rank with exactly the same observation-only code as in a proposal.
            options = [
                trial
                for lib in libraries
                for trial in engine.proposals(co, support, lib, peak_limit=limit)
            ]
            raw = any(match(target, m, c) and m.plausible(c) for m, c in options)
            near = axis_matches(metrics(co, tag, limit), edges)
            oracle = any(potential(target, numbers, blocks, candidate) for candidate in near)
            stats[f"shortlist_{limit}"] += int(raw)
            stats[f"other_{limit}"] += int(raw and not previous)
            stats[f"near_{limit}"] += int(oracle)
            stats[f"missed_{limit}"] += int(oracle and not raw and not previous)


if __name__ == "__main__":
    metric_reach.main(Reach())
