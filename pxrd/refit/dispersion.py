"""Compare nearby mixtures under random phase-dependent shifts and peak widths.

Integrate a small linearized random effect for each selected component. The
input-only F/FB candidate set and its baseline scores stay fixed. Results from
a previous prediction on the same observation are never treated as labels.
"""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.refit import run
from pxrd.refit.choice import select
from pxrd.refit.fit import Background
from pxrd.refit.flexible import Flexible, Response
from pxrd.refit.quantize import revise
from pxrd.refit.select import read

# Perturbation sizes fixed by the independent code that made the first training set.
RATE = 0.20
WIDTH = 0.06 / np.sqrt(3)
DILATION = 1e-4
ANGLE = np.linspace(5, 90, 8501)
MOVE = 2 * np.degrees(np.tan(np.radians(ANGLE * 0.5))) * DILATION


def gain(residual, effects, nuisance):
    """Gaussian log marginal likelihood ratio on the nuisance-free subspace."""
    r = np.asarray(residual, float)
    z, x = (np.asarray(a, float) for a in (effects, nuisance))
    if (
        r.ndim != 1
        or not len(r)
        or any(a.ndim != 2 or a.shape[1] != len(r) for a in (z, x))
        or not all(np.isfinite(v).all() for v in (r, z, x))
    ):
        raise ValueError("incompatible random effect design")
    if len(x):
        # Small Gram system also covers rank-deficient coincident phases.
        basis = np.linalg.pinv(x @ x.T, rcond=1e-12, hermitian=True)
        z = z - ((z @ x.T) @ basis) @ x
    gram = np.eye(len(z)) + z @ z.T
    chol = np.linalg.cholesky(gram)
    part = np.linalg.solve(chol, z @ r)
    return float(0.5 * (part @ part) - np.log(np.diag(chol)).sum())


def relative(scan, fit):
    rows, h = fit.rows, fit.shape
    design = scan.design(rows, h)
    scale = fit.amplitudes / np.maximum(design.max(axis=1), 1e-12)
    derivative = np.gradient(design, 0.01, axis=1) * scale[:, None]
    lower = scan.design(rows, h._replace(width=h.width * 0.995))
    upper = scan.design(rows, h._replace(width=h.width * 1.005))
    width = ((upper - lower) / 0.01) * scale[:, None]
    shared = np.vstack([design, derivative.sum(axis=0), width.sum(axis=0)])
    random = np.vstack([derivative * MOVE, width * WIDTH])
    precision = scan.counts / np.maximum(fit.mean, max(0.25 / scan.counts, 1e-5))
    bg = Background(precision)
    contrast = gain(bg.project(scan.y - fit.mean), bg.project(random), bg.project(shared))
    return float(np.logaddexp(np.log1p(-RATE), np.log(RATE) + contrast))


def adjusted(record, changes):
    base = np.asarray(record["base"], float)
    x = np.asarray(changes, float)
    if base.shape != x.shape or not np.isfinite(x).all():
        raise ValueError("inconsistent dispersion evidence")
    # A grossly misspecified trace cannot give a proposal an unbounded bonus.
    delta = 3.0 * np.tanh((x - x[base.argmax()]) / 3.0)
    return select(dict(record, base=(base + delta).tolist()))


def predict(y, log, record, db, *, smooth=False, instrument=None):
    if smooth and instrument is not None:
        raise ValueError("choose only one correction")
    method = instrument or ("smooth" if smooth else "dispersion")
    groups = record["groups"]
    previous = record["balanced"]
    if select(record) != previous:
        raise ValueError("frozen FB answer not reproduced")
    depth = len(previous)
    if not 1 <= depth <= 4 or record["original"] != log["levels"][depth - 1]["rows"]:
        raise ValueError("inconsistent input fit")
    available = {tuple(g) for g in log["shortlist"][depth - 1]}
    if any(len(set(g)) != depth or len(g) != depth or tuple(g) not in available for g in groups):
        raise ValueError("unregistered mixture")
    result = dict(original=record["original"], balanced=previous)
    result[method] = previous
    # Skip cases where every candidate is already structurally compatible.
    if len(groups) == 1 or all(len(v) == len(groups) for v in record["peers"]):
        return result
    if log["contrast"]["depth"] != depth:
        raise ValueError("phase count changed")
    scan = Flexible(y, db)
    scan.counts = revise(y, scan.counts)
    shape = Response(**log["contrast"]["shape"])
    if instrument == "crowding":
        from pxrd.refit.crowding import predict as corrected

        result[method], result["evidence"] = corrected(scan, shape, record)
        return result
    if instrument in ("texture", "rings"):
        from pxrd.refit.texture import evidence as intensity

        changes = intensity(scan, shape, groups, instrument)
        result[method] = adjusted(record, changes)
        result["evidence"] = changes
        return result
    if instrument in ("trend", "voigt"):
        if instrument == "trend":
            from pxrd.refit.trend import evidence as background

            changes = background(scan, shape, groups, previous)
        else:
            from pxrd.refit.voigt import evidence as line_shape

            changes = line_shape(scan, shape, groups)
        result[method] = adjusted(record, changes)
        result["evidence"] = changes
        return result
    if instrument:
        from pxrd.refit.instrument import evidence as physical

        changes = physical(scan, shape, groups, instrument)
        result[method] = adjusted(record, changes)
        result["evidence"] = changes
        return result
    if smooth:
        from pxrd.refit.smooth import evidence as profile

        changes, selected = profile(scan, shape, groups, previous)
        result["smooth"] = adjusted(record, changes)
        result["intervals"] = selected
        result["evidence"] = changes
        return result
    evidence = []
    for group in groups:
        fit = scan.fit(tuple(group), shape)
        if not fit.active:
            raise ValueError("inactive mixture in near-tie list")
        evidence.append(relative(scan, fit))
    result["dispersion"] = adjusted(record, evidence)
    result["evidence"] = evidence
    return result


def task(i):
    name = names[i]
    return name, predict(
        profiles[i],
        logs[name],
        decisions[name],
        run.db,
        smooth=use_smooth,
        instrument=use_instrument,
    )


def main(args):
    global names, profiles, logs, decisions, use_smooth, use_instrument
    use_smooth = args.smooth
    use_instrument = args.instrument
    method = use_instrument or ("smooth" if use_smooth else "dispersion")
    names, _, profiles = run.read(args.inputs)
    logs, decisions = map(read, (args.log, args.decisions))
    if set(names) != logs.keys() or logs.keys() != decisions.keys():
        raise ValueError("observation mismatch")
    counts = Counter()
    with args.output.open("x") as out, Pool(args.workers, initializer=run.startup) as pool:
        for j, (key, item) in enumerate(pool.imap(task, range(len(names))), 1):
            counts.update(
                compared=int("evidence" in item),
                changed=int(item["balanced"] != item[method]),
            )
            print(json.dumps([key, item], separators=(",", ":"), allow_nan=False), file=out)
            if j % 200 == 0 or j == len(names):
                print(j, dict(counts), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("log", type=Path)
    parser.add_argument("decisions", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--workers", default=1, type=int)
    correction = parser.add_mutually_exclusive_group()
    correction.add_argument(
        "--instrument",
        choices=("profile", "caglioti", "trend", "crowding", "voigt", "texture", "rings"),
    )
    correction.add_argument(
        "--smooth", action="store_true", help="replace the Poisson background model"
    )
    main(parser.parse_args())
