"""Generate a held-out phase from a site swap or paired analogue substitution."""

from itertools import combinations, product

import numpy as np
import pxrd_cpu

from pxrd.library import SYMBOL
from pxrd.prototypes import substitute
from pxrd.refit.lines import inputs
from pxrd.refit.strain import Conditional


def swaps(elements, groups):
    """Assign a different element to each of two existing site types."""
    target = tuple(sorted(elements))
    if target in groups:
        for pair in combinations(target, 2):
            yield groups[target], pair, pair[::-1], 0.0


def pairs(elements, groups):
    """Two jointly changed types, restricted to different source element sets."""
    targets = set(elements)
    for new in combinations(sorted(targets), 2):
        keep = targets - set(new)
        choices = []
        for a, b in product(*(substitute.related(i) for i in new)):
            cost = a[0] + b[0]
            old = (a[1], b[1])
            if cost > 7.0 or a[1] == b[1] or set(old) == set(new) or keep.intersection(old):
                continue
            source = tuple(sorted(keep | set(old)))
            if source in groups:
                choices.append((cost, groups[source], old))
        used = set()
        for cost, code, old in sorted(choices):
            if code in used:
                continue
            used.add(code)
            yield code, old, new, cost
            if len(used) == 6:
                break


def replaced(z, old, new):
    """Simultaneous substitution, preserving sites and distinct atom types."""
    if (
        len(old) != 2
        or len(new) != 2
        or len(set(old)) != 2
        or len(set(new)) != 2
        or not set(old).issubset(z)
        or (set(z) - set(old)).intersection(new)
        or not all(1 <= i <= 118 for i in new)
        or any(a == b for a, b in zip(old, new))
    ):
        raise ValueError("expected a bijective replacement on two distinct sites")
    source = np.frombuffer(z, "u1")
    output = source.copy()
    for i, j in zip(old, new):
        output[source == i] = j
    return output


def construct(co, spec, scale):
    row, old, new = spec
    z, f, cell = inputs(co.scan.db, row)
    if len(z) > 48:
        return None
    name = "paired-" + "-".join(SYMBOL[a] + "-" + SYMBOL[b] for a, b in zip(old, new))
    model = substitute.Model(
        replaced(z, old, new),
        np.frombuffer(f, "<f8").reshape(-1, 3),
        substitute.Substitution(name),
    )
    lat = np.frombuffer(cell, "<f8").reshape(3, 3) * (1 + scale)
    peaks = pxrd_cpu.bragg(*model.vectors(lat), 0.0)
    if not len(peaks):
        return None
    return co.gain(peaks, 0), model, lat


def search(scan, parents, shape, elements):
    if len(elements) < 2:
        return None
    co = Conditional(scan, parents, shape)
    target = sorted(SYMBOL.index(s) for s in elements)
    broad = [
        t
        for generator in (swaps, pairs)
        for spec, scale in substitute.screen(co, target, generator)
        if (t := construct(co, spec, scale)) is not None
    ]
    return substitute.finish(scan, parents, shape, co, target, broad)
