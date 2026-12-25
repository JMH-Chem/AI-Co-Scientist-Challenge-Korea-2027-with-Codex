"""Predeclared tests on clean controls or a frozen synthetic tuning set."""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np
from pymatgen.analysis.diffraction.xrd import XRDCalculator
from pymatgen.core import Structure

from pxrd.library import SYMBOL
from pxrd.prototypes import (
    decorate,
    metric_reach,
    orbits_control,
    partitions,
    variants,
    wyckoff_reach,
)
from pxrd.refit.spectral import Instrument, Spectrum
from pxrd.refit.strain import Conditional

SEED = 20730211


def controls(rows, kind, arity, rng):
    numbers = orbits_control.SPECIES[arity]
    pool = [r for r in rows if r["family"] == kind and len(set(r["sites"])) == arity]
    used = 0
    for i in rng.permutation(len(pool)):
        cell = decorate.from_json(pool[i])
        model = decorate.Model(cell, numbers)
        lattice = cell.cell * np.cbrt(partitions.REFERENCE * len(cell.sites))
        if model.plausible(lattice):
            yield Structure(lattice, np.asarray(numbers)[cell.sites], cell.frac)
            used += 1
            if used == orbits_control.PER_GROUP:
                return
    raise ValueError("too few valid control structures")


def positive(pin):
    rows = partitions.read(Path("partitions.json"), pin)
    axes, ortho = variants.blocks(rows)
    xrd = XRDCalculator(wavelength=1.54184)
    rng = np.random.default_rng(SEED)
    result = {}
    for kind, solver in (("axial", axes), ("ortho", ortho)):
        for k in (2, 3):
            stats = Counter()
            support = frozenset(SYMBOL[z] for z in orbits_control.SPECIES[k])
            for target in controls(rows, kind, k, rng):
                y = orbits_control.simulate(xrd.get_pattern(target, two_theta_range=(5, 90)))
                scan = Spectrum(y, None, count_scale=1e5)
                co = Conditional(scan, (), Instrument(False, orbits_control.WIDTH, eta=0))
                choices = solver.proposals(co, support, solver.library)
                stats["tested"] += 1
                stats["blind"] += int(orbits_control.hit(target, choices))
            result[kind + str(k)] = stats
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("pin")
    parser.add_argument("--positive", action="store_true")
    args = parser.parse_args()
    if args.positive:
        print(json.dumps(positive(args.pin), sort_keys=True))
    else:
        metric_reach.main(
            wyckoff_reach.Reach(args.pin, name="partitions", loader=partitions.libraries)
        )
