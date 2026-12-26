"""Reassign complete crystallographic orbits on a fixed generated lattice.

No atom, cell parameter, site coordinate, parent structure or phase count
may move. Only the observed elements can be assigned. Both the old public
fit and the already generated structure must lose independent window checks.
"""

import argparse
import copy
import json
import math
import time
from collections import Counter
from itertools import product
from pathlib import Path

import numpy as np
import pxrd_cpu
import spglib
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.library import SYMBOL
from pxrd.prototypes import adequacy, confirm, substitute, window
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit import run
from pxrd.refit.select import read
from pxrd.refit.spectral import Instrument, Spectrum
from pxrd.refit.strain import Conditional

MAX_ORBITS = 5
FINALISTS = 4


def assignments(numbers, equivalent, elements, fixed):
    """Enumerate one species per orbit and enforce exact element coverage."""
    original, reverse = np.unique(numbers, return_inverse=True)
    _, labels = np.unique(equivalent, return_inverse=True)
    labels = labels.ravel()
    if (
        numbers.ndim != 1
        or not len(numbers)
        or len(labels) != len(numbers)
        or not 1 <= len(original) <= 4
        or set(original) | set(fixed) != set(elements)
        or not all(0 < z < len(SYMBOL) for z in elements)
        or any(len(set(numbers[labels == i])) != 1 for i in np.unique(labels))
    ):
        raise ValueError("inconsistent measured support or orbit labels")
    if labels.max() >= MAX_ORBITS:
        labels = reverse.ravel()
    groups = int(labels.max()) + 1
    gap = frozenset(elements) - set(fixed)
    supports = [frozenset(original), gap, *(gap | {z} for z in sorted(fixed))]
    for support in dict.fromkeys(supports):
        if not 1 <= len(support) <= min(4, groups):
            continue
        for order in product(sorted(support), repeat=groups):
            if set(order) != support:
                continue
            sites = np.array(order, dtype="u1")[labels]
            if not np.array_equal(sites, numbers):
                yield sites


def observed(db, elements, parents):
    fixed = set()
    for row in parents:
        result = db.execute("select numbers from systems where id=?", (row + 1,)).fetchone()
        if result is None:
            raise ValueError("missing co-phase")
        fixed.update(map(int, np.frombuffer(result[0], "<i4")))
    return {SYMBOL.index(s) for s in elements}, fixed


def candidates(atom, co, elements, fixed):
    lattice = atom.lattice.matrix
    xyz = np.asarray(atom.frac_coords, "<f8")
    z = np.array(atom.atomic_numbers, dtype="u1")
    info = spglib.get_symmetry_dataset((lattice, xyz, z), symprec=0.001)
    if info is None:
        return [], 0
    nearest = atom.distance_matrix
    np.fill_diagonal(nearest, min(atom.lattice.get_lll_reduced_lattice().abc))
    site_bytes, cell_bytes = xyz.tobytes(), np.asarray(lattice, "<f8").tobytes()
    options = []
    count = 0
    for sites in assignments(z, info.equivalent_atoms, elements, fixed):
        radii = substitute.RADIUS[sites]
        if np.any(nearest < 0.58 * (radii[:, None] + radii)):
            continue
        count += 1
        peaks = pxrd_cpu.bragg(sites.tobytes(), site_bytes, cell_bytes, 0.0)
        if not len(peaks):
            continue
        score = co.gain(peaks, 0)
        if score > 0:
            options.append((score, sites, peaks))
            options.sort(key=lambda t: -t[0])
            del options[FINALISTS:]
    return options, count


def decorate(atom, base, sites, fit, penalty):
    updated = Structure(atom.lattice, sites.tolist(), atom.frac_coords)
    # Do not propagate symmetry or displacement diagnostics of a different
    # chemical decoration. Retain the parameter cost of the original site fit.
    model = {k: base[k] for k in ("parents", "witness", "edge") if k in base}
    model.update(
        identifier="color-" + base["identifier"],
        cif=str(CifWriter(updated)),
        elements=sorted(updated.symbol_set),
        split=fit.shape.split,
        width=float(fit.shape.width),
        height=fit.amplitudes.tolist(),
        dev=float(fit.dev),
        penalty=penalty,
    )
    return model


def propose(y, elements, db, log, baseline):
    validate_decisions(log, baseline)
    old = baseline["model"]
    if old is None:
        return baseline, Counter()
    stats = Counter(generated=1)
    atom = Structure.from_str(old["cif"], fmt="cif")
    if not atom.is_ordered or set(atom.symbol_set) != set(old["elements"]):
        raise ValueError("invalid generated phase")
    parents = tuple(old["parents"])
    level = log["levels"][len(baseline["original"]) - 1]
    symbols, fixed = observed(db, elements, parents)
    shape = Instrument(old["split"], old["width"])
    scan = Spectrum(y, db)
    co = Conditional(scan, parents, shape)
    options, count = candidates(atom, co, symbols, fixed)
    stats.update(trials=count, alternatives=int(count > 0))
    if not options:
        return baseline, stats
    cost = old.get("penalty", 0.0) + 2 * math.log1p(count)
    original = confirm.setup(y, db)
    previous = confirm.indexed(original, old)
    if not previous.active:
        return baseline, stats
    public = confirm.setup(y, db)
    before = confirm.incumbent(public, level)
    rows = (-1, *parents)
    accepted = []
    for _, sites, peaks in options:
        view = copy.copy(scan)
        view.peaks = {**scan.peaks, -1: peaks}
        fit = view.fit(rows, view.refine(rows, shape))
        if not fit.active or not window.strong(level["dev"], fit.dev, cost):
            continue
        proposal = decorate(atom, old, sites, fit, cost)
        stats["checked"] += 1
        change = window.evidence(original, confirm.setup(y, db), previous, proposal)
        if not change or change["new"] + cost > adequacy.LIMIT:
            continue
        approval = window.evidence(public, confirm.setup(y, db), before, proposal)
        if approval:
            accepted.append((proposal, approval, change))
    if not accepted:
        return baseline, stats
    model, approval, change = min(accepted, key=lambda v: v[1]["new"])
    updated = dict(baseline, model=model, confirmation=approval, replacement=change)
    public_record = dict(original=baseline["original"], dev=baseline["dev"], model=None)
    if adequacy.decision(log, public_record, updated)[0] != "added":
        raise ValueError("proposal failed final checks")
    stats["replaced"] += 1
    return updated, stats


def main(args):
    solver = propose
    if args.coupled:
        from pxrd.prototypes.coupled import propose as solver
    elif args.fourier:
        from pxrd.prototypes.fourier import propose as solver
    elif args.edit:
        from pxrd.prototypes.edit import propose as solver

    ids, elements, data = run.read(args.inputs)
    logs, frozen = read(args.fits), read(args.window)
    if not ids or set(ids) != logs.keys() or set(ids) != frozen.keys():
        raise ValueError("unmatched observations")
    run.startup()
    totals = Counter()
    t = time.monotonic()
    with args.output.open("x") as out:
        for j, sid in enumerate(ids):
            record, stats = solver(data[j], elements[j], run.db, logs[sid], frozen[sid])
            totals.update(stats)
            print(json.dumps([sid, record], allow_nan=False, separators=(",", ":")), file=out)
            if j + 1 in (1, 10, len(ids)) or (j + 1) % 200 == 0:
                out.flush()
                print(j + 1, dict(totals), round(time.monotonic() - t, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs", "fits", "window", "output"):
        p.add_argument(name, type=Path)
    methods = p.add_mutually_exclusive_group()
    methods.add_argument("--coupled", action="store_true", help="edit two occupied orbits together")
    methods.add_argument("--edit", action="store_true", help="one-orbit geometry control")
    methods.add_argument("--fourier", action="store_true", help="include profile gradient maxima")
    main(p.parse_args())
