"""Test a fully ordered derivative by omitting one species or one site orbit.

The starting PXRD screen uses the public parent only. Recompute all intensities
after the deletion, before any comparison with other generated structures.
"""

import numpy as np
import pxrd_cpu
import spglib

from pxrd.library import SYMBOL
from pxrd.prototypes import substitute
from pxrd.refit.lines import inputs
from pxrd.refit.strain import Conditional


def intact(elements, groups):
    """Find parents with the same chemistry but a possibly different ratio."""
    key = tuple(sorted(elements))
    if key in groups:
        yield groups[key], 0, 0, 0.0


def additional(elements, groups):
    """Consider one extra element. Exclude the very broad unary search."""
    if len(elements) < 2:
        return
    for old in range(1, 95):
        if old in elements:
            continue
        key = tuple(sorted([*elements, old]))
        if key in groups:
            yield groups[key], old, 0, 0.0


def surviving(z, old, equivalent=None):
    """Return site masks that retain most atoms and most scattering power."""
    x = np.frombuffer(z, "u1")
    if old:
        if old not in x or equivalent is not None:
            raise ValueError("expected an extra species present on the parent")
        candidates = [(-1, x != old)]
    else:
        eq = np.asarray(equivalent)
        if (
            eq.shape != x.shape
            or eq.dtype.kind not in "iu"
            or np.any(eq < 0)
            or np.any(eq >= len(x))
            or np.any(x[eq] != x)
            or np.any(eq[eq] != eq)
        ):
            raise ValueError("invalid site partition")
        candidates = [
            (int(rep), eq != rep) for rep in np.unique(eq) if np.any((x == x[rep]) & (eq != rep))
        ]
    count = 0
    for orbit, keep in candidates:
        if 3 * int(keep.sum()) < 2 * len(x) or 3 * int(x[keep].sum()) < 2 * int(x.sum()):
            continue
        yield orbit, keep
        count += 1
        if count == 6:
            break


def construct(co, spec, scale):
    row, old, _ = spec
    z, f, cell = inputs(co.scan.db, row)
    if not 3 <= len(z) <= 48:
        return
    x = np.frombuffer(z, "u1")
    frac = np.frombuffer(f, "<f8").reshape(-1, 3)
    lat = np.frombuffer(cell, "<f8").reshape(3, 3)
    equivalent = None
    if not old:
        symmetry = spglib.get_symmetry((lat, frac, x), symprec=0.04)
        if symmetry is None:
            return
        equivalent = symmetry["equivalent_atoms"]
    start = lat * (1 + scale)
    for orbit, keep in surviving(z, old, equivalent):
        label = SYMBOL[old] if old else f"orbit{orbit}"
        model = substitute.Model(x[keep], frac[keep], substitute.Substitution(f"vacancy-{label}"))
        peaks = pxrd_cpu.bragg(*model.vectors(start), 0.0)
        if len(peaks):
            yield co.gain(peaks, 0), model, start


def search(scan, parents, shape, elements):
    co = Conditional(scan, parents, shape)
    target = sorted(SYMBOL.index(s) for s in elements)
    broad = []
    for changes in (intact, additional):
        for spec, scale in substitute.screen(co, target, changes)[:12]:
            broad.extend(construct(co, spec, scale))
    if not broad:
        return None
    return substitute.finish(scan, parents, shape, co, target, broad)
