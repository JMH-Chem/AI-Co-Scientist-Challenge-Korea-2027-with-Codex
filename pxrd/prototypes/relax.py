"""Refine promising rejected prototypes under full space-group symmetry.

Existing strict acceptances are never overwritten. When the challenger has more
free parameters, charge a log(sample size) penalty per fitted coordinate.
"""

import argparse
import json
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.prototypes.complete import choose
from pxrd.prototypes.confirm import confirm
from pxrd.prototypes.freeze import merge
from pxrd.prototypes.sites import Coordinates, refine
from pxrd.refit import run
from pxrd.refit.select import read
from pxrd.refit.spectral import Instrument, Spectrum
from pxrd.refit.strain import Conditional


def improve(scan, item):
    s = Structure.from_str(item["cif"], fmt="cif")
    if set(s.symbol_set) != set(item["elements"]):
        raise ValueError("inconsistent generated structure")
    model = Coordinates.prepare(s)
    if model is None or not len(model.modes):
        return None
    shape = Instrument(item["split"], item["width"])
    parents = tuple(item["parents"])
    co = Conditional(scan, parents, shape)
    p, delta = refine(co, model)
    if delta <= 1.0:
        return None
    final = model.validated(p)
    if final is None:
        return None
    scan.peaks[-1] = model.reflections(p)
    rows = (-1, *parents)
    best = scan.fit(rows, scan.refine(rows, shape))
    if not best.active or best.dev >= item["dev"]:
        return None
    penalty = len(model.modes) * np.log(len(scan.y)) + p @ p
    return dict(
        item,
        dev=float(best.dev),
        height=best.amplitudes.tolist(),
        width=float(best.shape.width),
        edge=final.lattice.matrix.tolist(),
        identifier="refined-" + item["identifier"],
        cif=str(CifWriter(final)),
        internal=len(model.modes),
        symmetry=model.symmetry,
        penalty=float(penalty),
    )


def propose(y, db, level, base, challengers):
    merge([base, *challengers])
    if level["rows"] != base["original"] or level["dev"] != base["dev"]:
        raise ValueError("unmatched primary fit")
    stats = Counter()
    if choose(base, 0.90):
        stats["previous"] += 1
        return base, stats
    selected = [t for t in challengers if choose(t, 0.20)]
    if not selected:
        return base, stats
    scan = Spectrum(y, db)
    options = []
    for item in selected:
        stats["screened"] += 1
        new = improve(scan, item["model"])
        if new is None:
            continue
        stats["improved"] += 1
        adjusted = new["dev"] + new["penalty"]
        if choose(dict(item, model={"dev": adjusted}), 0.90):
            options.append((adjusted, new))
    for _, trial in sorted(options, key=lambda t: t[0]):
        stats["checked"] += 1
        approved, report = confirm(y, db, level, trial)
        if approved:
            stats["accepted"] += 1
            return dict(base, model=trial, confirmation=report), stats
    return base, stats


def worker(i):
    key = ids[i]
    record = first[key]
    level = fits[key]["levels"][len(record["original"]) - 1]
    return key, *propose(y[i], run.db, level, record, [branch[key] for branch in trials])


def main(args):
    global ids, y, first, fits, trials
    ids, _, y = run.read(args.inputs)
    first = read(args.baseline)
    fits = read(args.fits)
    trials = list(map(read, args.proposals))
    if any(g.keys() != set(ids) for g in [first, fits, *trials]):
        raise ValueError("different observations")
    start = time.monotonic()
    total = Counter()
    with args.output.open("x") as f, Pool(args.workers, initializer=run.startup) as pool:
        for j, (key, record, stats) in enumerate(pool.imap(worker, range(len(ids))), 1):
            print(json.dumps([key, record], allow_nan=False, separators=(",", ":")), file=f)
            total.update(stats)
            if j in [1, 10, len(ids)] or j % 100 == 0:
                f.flush()
                print(j, dict(total), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("baseline", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("proposals", type=Path, nargs="+")
    p.add_argument("--workers", type=int, default=2)
    main(p.parse_args())
