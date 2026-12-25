"""Fill a vacant symmetry orbit in a public host with one missing element.

This is a limited search over fractional offsets. The proposed positions are
not measured interstitial occupancies. Every screen uses only the observed
pattern, its elements and the common masked library of possible hosts.
"""

from itertools import product

import numpy as np
import pxrd_cpu
import spglib
from pymatgen.core import Lattice

from pxrd.library import SYMBOL
from pxrd.prototypes import substitute
from pxrd.refit.lines import inputs
from pxrd.refit.strain import Conditional

# Cubic and hexagonal special positions, with an origin at the first host atom.
OFFSETS = np.unique(
    np.array(
        [
            *product((0.0, 0.25, 0.5, 0.75), repeat=3),
            *product((0.0, 1 / 3, 2 / 3), (0.0, 1 / 3, 2 / 3), (0.0, 0.25, 0.5, 0.75)),
        ]
    ),
    axis=0,
)


def hosts(elements, groups):
    """Candidate host chemistry is the target less exactly one species."""
    if not 2 <= len(elements) <= 4 or len(set(elements)) != len(elements):
        return
    for new in sorted(elements):
        parent = tuple(sorted(set(elements) - {new}))
        if parent in groups:
            yield groups[parent], 0, new, 0.0


def orbit(point, symmetry):
    """Full orbit modulo lattice translations, without repeated special positions."""
    rotations, translations = symmetry["rotations"], symmetry["translations"]
    values = rotations @ np.asarray(point) + translations
    # Quantize before wrapping. Floating-point remainder can otherwise leave
    # distinct bit patterns for two copies of one special position.
    grid = 10_000_000
    positions = np.rint(values * grid).astype(np.int64) % grid
    return np.unique(positions, axis=0) / grid


def fill(numbers, frac, cell, new):
    """Try the four most spacious admissible unoccupied orbits in a host."""
    z = np.asarray(numbers)
    if (
        z.ndim != 1
        or z.dtype != np.uint8
        or not 1 <= len(z) <= 24
        or new in z
        or not 1 <= new < len(SYMBOL)
        or np.shape(frac) != (len(z), 3)
        or np.shape(cell) != (3, 3)
        or not np.isfinite(cell).all()
        or not np.isfinite(frac).all()
    ):
        raise ValueError("invalid interstitial inputs")
    maximum = min(12, 2 * len(z), int(z.sum()) // new)
    if not maximum:
        return
    symmetry = spglib.get_symmetry((cell, frac, z), symprec=0.001)
    if symmetry is None:
        return
    lattice = Lattice(cell)
    seeds = (frac[0] + OFFSETS) % 1
    distance = lattice.get_all_distances(seeds, frac)
    limit = substitute.RADIUS[z] + substitute.RADIUS[new]
    clearance = (distance / limit).min(axis=1)
    seen = set()
    used = 0
    for i in np.argsort(-clearance, kind="stable"):
        if clearance[i] < 0.58:
            break
        sites = orbit(seeds[i], symmetry)
        if len(sites) > maximum or sites.tobytes() in seen:
            continue
        seen.add(sites.tobytes())
        proposal = substitute.Model(
            np.concatenate((z, np.full(len(sites), new, dtype=np.uint8))),
            np.vstack((frac, sites)).astype("<f8"),
            substitute.Substitution(f"interstitial-{SYMBOL[new]}-{len(sites)}"),
        )
        if proposal.plausible(cell):
            yield proposal
            used += 1
            if used == 4:
                return


def construct(co, spec, scale):
    row, _, new = spec
    z, f, cell = inputs(co.scan.db, row)
    if not 1 <= len(z) <= 24:
        return
    start = np.frombuffer(cell, "<f8").reshape(3, 3) * (1 + scale)
    frac = np.frombuffer(f, "<f8").reshape(-1, 3)
    for model in fill(np.frombuffer(z, "u1"), frac, start, new):
        peaks = pxrd_cpu.bragg(*model.vectors(start), 0.0)
        if len(peaks):
            yield co.gain(peaks, 0), model, start


def search(scan, parents, shape, elements):
    if not 2 <= len(elements) <= 4:
        return None
    co = Conditional(scan, parents, shape)
    target = sorted(SYMBOL.index(s) for s in elements)
    broad = [
        trial
        for spec, scale in substitute.screen(co, target, hosts)[:10]
        for trial in construct(co, spec, scale)
    ]
    return substitute.finish(scan, parents, shape, co, target, broad)
