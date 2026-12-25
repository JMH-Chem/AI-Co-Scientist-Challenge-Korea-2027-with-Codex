"""Positive controls using only clean scans made from the axial orbit bank."""

import json
from collections import Counter
from pathlib import Path

import numpy as np
from pymatgen.analysis.diffraction.xrd import XRDCalculator
from pymatgen.core import Structure

from pxrd.library import SYMBOL
from pxrd.prototypes import cells, cubic, decorate, motif_reach, orbits
from pxrd.refit.spectral import Instrument, Spectrum
from pxrd.refit.strain import Conditional

WIDTH = 0.12
PER_GROUP = 8
SPECIES = {2: (22, 34), 3: (8, 22, 38)}


def simulate(pattern):
    grid = np.linspace(5, 90, 8501)
    peaks = np.exp(-4 * np.log(2) * ((grid[None, :] - pattern.x[:, None]) / WIDTH) ** 2)
    y = pattern.y @ peaks
    if not np.isfinite(y).all() or y.max() <= 0:
        raise ValueError("expected nonzero diffraction")
    y = y / y.max() + 0.01
    return y / y.max()


def controls(block, numbers):
    used = 0
    for item in block.motifs:
        model = decorate.Model(item, numbers)
        lattice = item.cell * np.cbrt(20 * len(item.sites))
        if model.plausible(lattice):
            yield Structure(lattice, np.asarray(numbers)[item.sites], item.frac)
            used += 1
            if used == PER_GROUP:
                return
    raise ValueError("too few plausible controls")


def hit(structure, options):
    return any(m.plausible(c) and motif_reach.match(structure, m, c) for m, c in options)


def main():
    (family,) = orbits.libraries(Path("orbits.json"))
    results = {}
    xrd = XRDCalculator(wavelength=1.54184)
    for (arity, hexagonal), block in sorted(family.library.items()):
        stats = Counter()
        numbers = SPECIES[arity]
        elements = frozenset(SYMBOL[z] for z in numbers)
        for target in controls(block, numbers):
            y = simulate(xrd.get_pattern(target, two_theta_range=(5, 90)))
            scan = Spectrum(y, None, count_scale=1e5)
            co = Conditional(scan, (), Instrument(False, WIDTH, eta=0))
            choices = family.proposals(co, elements, family.library)
            stats["blind"] += int(hit(target, choices))
            _, signal, noise = cubic.filter_signal(co)
            a, _, c = target.lattice.abc
            fixed = cells.hypotheses(block, numbers, hexagonal, np.array([[a, c]]), signal, noise)
            stats["fixed"] += int(hit(target, ((m, lat) for _, _, m, lat in fixed)))
            stats["tested"] += 1
        results[("hex" if hexagonal else "square") + str(arity)] = stats
    print(json.dumps(results, sort_keys=True))


if __name__ == "__main__":
    main()
