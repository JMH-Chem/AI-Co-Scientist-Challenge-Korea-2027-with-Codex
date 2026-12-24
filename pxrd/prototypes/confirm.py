"""Confirm an additional generated phase against instrumental and texture errors.

Apply only after indexing. A stronger fit from the first two families is kept.
No challenge references, synthetic manifests or result flags are inputs.
"""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np
import pxrd_cpu
from pymatgen.core import Structure

from pxrd.prototypes.complete import choose
from pxrd.prototypes.freeze import combine, merge
from pxrd.refit import run
from pxrd.refit.flexible import Flexible, Response, from_record, prior
from pxrd.refit.metric import load_metric
from pxrd.refit.quantize import revise
from pxrd.refit.select import read
from pxrd.refit.strain import strained

ANGLE = np.linspace(5.0, 90.0, 8501)
# Synthetic stress model from pxrd.refit.simulate. The width perturbation
# is uniform on +/-6%, the next two terms have Gaussian perturbations.
WIDTH_SD = 0.06 / np.sqrt(3)
TEXTURE_SD = 0.085
POSITION_SD = np.hypot(0.006, 2 * np.degrees(np.tan(np.radians(ANGLE / 2))) * 0.0001)


def setup(y, db):
    scan = Flexible(y, db)
    scan.counts = revise(y, scan.counts)
    return scan


def incumbent(scan, record):
    if "metric_row" in record:
        row = record["metric_row"]
        model = load_metric(scan.db, row)
        if model is None:
            raise ValueError("expected a non-cubic strain model")
        scan.peaks[row] = model.values(np.array(record["metric"]))
    elif "shifted" in record:
        row = record["shifted"]
        scan.peaks[row] = strained(scan.bragg(row), record["scale"])
    return scan.polish(tuple(record["rows"]), from_record(record), steps=4)


def indexed(scan, model):
    s = Structure.from_str(model["cif"], fmt="cif")
    if not s.is_ordered or set(s.symbol_set) != set(model["elements"]):
        raise ValueError("invalid proposed material")
    scan.peaks[-1] = pxrd_cpu.bragg(
        bytes(s.atomic_numbers),
        np.asarray(s.frac_coords, dtype="<f8").tobytes(),
        np.asarray(s.lattice.matrix, dtype="<f8").tobytes(),
        0.0,
    )
    return scan.polish((-1, *model["parents"]), Response(model["split"], model["width"]), steps=4)


def uncertainty(scan, fit):
    """Variance of each predicted bin under small independent model errors."""
    rows = fit.rows
    h = fit.shape
    shapes = scan.design(rows, h)
    scale = fit.amplitudes / np.maximum(shapes.max(axis=1), 1e-12)
    phase = shapes * scale[:, None]
    gradient = np.gradient(phase, 0.01, axis=1)
    wide = scan.design(rows, h._replace(width=h.width * 1.005))
    thin = scan.design(rows, h._replace(width=h.width * 0.995))
    width = (wide - thin) * scale[:, None] / 0.01
    return np.sum(
        (phase * TEXTURE_SD) ** 2 + (gradient * POSITION_SD) ** 2 + (width * WIDTH_SD) ** 2, axis=0
    )


def gain(y, counts, first, second, var_a, var_b):
    """Use a common positive working variance for the two competing fits."""
    variance = np.maximum((first + second) * 0.5, 0.3 / counts) / counts + 0.5 * (var_a + var_b)
    return float(np.sum(((y - first) ** 2 - (y - second) ** 2) / variance))


def confirm(y, db, record, model):
    a, b = setup(y, db), setup(y, db)
    old = incumbent(a, record)
    new = indexed(b, model)
    if not new.active:
        return False, {"active": False}
    start = old.dev + prior(old.shape)
    end = new.dev + prior(new.shape)
    score = gain(a.y, a.counts, old.mean, new.mean, uncertainty(a, old), uncertainty(b, new))
    accept = end + max(120.0, 0.90 * (start - 8501)) < start and score > 120.0
    return accept, {"active": True, "old": float(start), "new": float(end), "stressed": score}


def reconsider(y, db, level, base, trial):
    # Enforce the same original references and the same fitted deviance.
    merge([base, trial])
    if level["rows"] != trial["original"] or level["dev"] != trial["dev"]:
        raise ValueError("incompatible measured fit")
    if choose(base, 0.90):
        return base, "first"
    if not choose(trial, 0.90):
        return base, "unchanged"
    approved, check = confirm(y, db, level, trial["model"])
    result = dict(trial if approved else base)
    result["confirmation"] = check
    return result, "approved" if approved else "withheld"


def main(args):
    ids, _, y = run.read(args.inputs)
    first = combine(args.primary)
    extra = read(args.challenger)
    fits = read(args.fits)
    if not set(ids) == first.keys() == extra.keys() == fits.keys():
        raise ValueError("different observation sets")
    run.startup()
    counts = Counter()
    with args.output.open("x") as out:
        for i, sid in enumerate(ids):
            level = fits[sid]["levels"][len(first[sid]["original"]) - 1]
            result, status = reconsider(y[i], run.db, level, first[sid], extra[sid])
            counts[status] += 1
            print(json.dumps([sid, result], allow_nan=False, separators=(",", ":")), file=out)
    print(dict(counts), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("challenger", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--primary", nargs="+", type=Path, required=True)
    main(p.parse_args())
