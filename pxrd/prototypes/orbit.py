"""Search a changed number of chemical species on fully occupied public sites.

An extra donor type can be identified with an existing target type. Conversely
one complete symmetry orbit can change its type if another orbit of the same
element remains. No atoms, vacancies or fractional occupancies are introduced.
"""

import numpy as np
import pxrd_cpu
import spglib

from pxrd.library import SYMBOL
from pxrd.prototypes import substitute
from pxrd.refit.lines import inputs
from pxrd.refit.strain import Conditional


def collapsed(elements, groups):
    target = frozenset(elements)
    for new in sorted(target):
        used = 0
        for cost, old in substitute.related(new):
            if old in target:
                continue
            source = tuple(sorted(target | {old}))
            if source in groups:
                yield groups[source], old, new, cost
                used += 1
                if used == 6:
                    break


def expanded(elements, groups):
    target = frozenset(elements)
    for new in sorted(target):
        source = tuple(sorted(target - {new}))
        if source not in groups:
            continue
        for cost, old in substitute.related(new):
            if old in source:
                yield groups[source], old, new, cost


def recolor(z, old, new, equivalent=None):
    """Change either all occurrences or one complete orbit of an element."""
    x = np.frombuffer(z, "u1")
    if not 1 <= new <= 118 or old == new or old not in x:
        raise ValueError("invalid replacement")
    if equivalent is None:
        if new not in x:
            raise ValueError("an existing destination element is required")
        changed = x.copy()
        changed[x == old] = new
        yield -1, changed
        return
    eq = np.asarray(equivalent)
    if (
        new in x
        or eq.shape != x.shape
        or eq.dtype.kind not in "iu"
        or np.any(eq < 0)
        or np.any(eq >= len(x))
        or np.any(x[eq] != x)
        or np.any(eq[eq] != eq)
    ):
        raise ValueError("invalid symmetry partition or new element")
    orbits = np.unique(eq[x == old])
    if len(orbits) < 2:
        return
    for orbit in orbits[:6]:
        changed = x.copy()
        changed[eq == orbit] = new
        yield int(orbit), changed


def construct(co, spec, scale, split):
    row, old, new = spec
    z, f, cell = inputs(co.scan.db, row)
    if len(z) > 48 or (split and z.count(old) < 2):
        return
    frac = np.frombuffer(f, "<f8").reshape(-1, 3)
    lat = np.frombuffer(cell, "<f8").reshape(3, 3)
    equivalent = None
    if split:
        symmetry = spglib.get_symmetry((lat, frac, np.frombuffer(z, "u1")), symprec=0.04)
        if symmetry is None:
            return
        equivalent = symmetry["equivalent_atoms"]
    start = lat * (1 + scale)
    for orbit, numbers in recolor(z, old, new, equivalent):
        label = "collapse" if orbit == -1 else f"orbit{orbit}"
        name = f"{label}-{SYMBOL[old]}-{SYMBOL[new]}"
        model = substitute.Model(numbers, frac, substitute.Substitution(name))
        peaks = pxrd_cpu.bragg(*model.vectors(start), 0.0)
        if len(peaks):
            yield co.gain(peaks, 0), model, start


def search(scan, parents, shape, elements):
    co = Conditional(scan, parents, shape)
    target = sorted(SYMBOL.index(s) for s in elements)
    broad = []
    for split, changes in [(False, collapsed), (True, expanded)]:
        for spec, scale in substitute.screen(co, target, changes)[:16]:
            broad.extend(construct(co, spec, scale, split))
    if not broad:
        return None
    return substitute.finish(scan, parents, shape, co, target, broad)
