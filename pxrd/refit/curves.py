"""Independent profile diagnostics from registered PXRD inputs and an exported ZIP.

Neither simulation references, official outcomes, nor an earlier fit are
arguments. The per-case file is private to the analysis directory.
"""

import argparse
import json
import math
import re
import time
import zipfile
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import pxrd_cpu
from pymatgen.core import Structure

from pxrd.expand.precompute import init
from pxrd.prototypes.confirm import setup
from pxrd.refit import run
from pxrd.refit.fit import Background, deviance
from pxrd.refit.flexible import Response, prior
from pxrd.refit.lineup import digest
from pxrd.refit.report import TOTAL, unique

INPUTS = {
    "samples.json": "b47407f23fa5d0f13e8f3119dd2ab962cad049d12dae739331de168a4d066af7",
    "profiles.npz": "087821c0038a6fcde1d460bf52a68546b491a44d60423cbfdaf1825bac27bb09",
}
WINDOW = 200  # 200 consecutive 0.01 degree bins


def load(inputs, archive, expected):
    if digest(archive) != expected or any(digest(inputs / k) != v for k, v in INPUTS.items()):
        raise ValueError("changed inference input or ZIP")
    ids, elements, profiles = run.read(inputs)
    with zipfile.ZipFile(archive) as z:
        names = z.namelist()
        if (
            len(set(names)) != len(names)
            or sum(item.file_size for item in z.infolist()) > 256 << 20
        ):
            raise ValueError("unexpected archive contents")
        submitted = json.loads(z.read("predictions.json"), object_pairs_hook=unique)
        if len(ids) != TOTAL or submitted.keys() != set(ids):
            raise ValueError("prediction coverage")
        selected = {"predictions.json"}
        for files in submitted.values():
            if not isinstance(files, list) or not 1 <= len(files) <= 4:
                raise ValueError("invalid submission depth")
            if any(not re.fullmatch(r"cifs/(union|indexed)_[0-9]+[.]cif", f) for f in files):
                raise ValueError("unknown structure path")
            selected.update(files)
        if set(names) != selected:
            raise ValueError("extra or missing file")
        cifs = {name: z.read(name).decode("utf-8") for name in names if name != "predictions.json"}
    return ids, [
        (
            profiles[i],
            elements[i],
            [(f.startswith("cifs/indexed_"), cifs[f]) for f in submitted[sid]],
        )
        for i, sid in enumerate(ids)
    ]


def without(scan, fit, i):
    if not 0 <= i < len(fit.rows):
        raise ValueError("wrong phase")
    keep = fit.rows[:i] + fit.rows[i + 1 :]
    if keep:
        return scan.fit(keep, fit.shape).mean
    # Exactly the same two Fisher reweighting steps as Scan.fit, without
    # a phase column. An NNLS solver cannot consume an empty design.
    base = scan.full
    for _ in range(3):
        mean = np.maximum(base.baseline(scan.y), 0.05 / scan.counts)
        base = Background(1.0 / np.maximum(mean, max(0.25 / scan.counts, 1e-5)))
    return mean


def evidence(y, counts, full, reduced):
    """Decompose the Poisson deviance difference exactly over measured bins."""
    if any(a.shape != (8501,) or not np.isfinite(a).all() for a in (y, full, reduced)):
        raise ValueError("invalid profile")
    if np.min(y) < 0 or min(full.min(), reduced.min(), counts) <= 0 or not math.isfinite(counts):
        raise ValueError("invalid mean or count")
    a, b = np.maximum(full, 0.05 / counts), np.maximum(reduced, 0.05 / counts)
    gain = 2 * counts * (b - a + y * np.log(a / b))
    delta = float(gain.sum())
    check = deviance(y, b, counts) - deviance(y, a, counts)
    # Use a bound scaled to the two sums rather than the tiny difference.
    if not np.isclose(delta, check, rtol=1.0e-8, atol=1.0e-7 + 1.0e-13 * counts * float(y.sum())):
        raise ValueError("decomposition changed total deviance")
    prefix = np.cumsum(np.r_[0.0, gain])
    windows = prefix[WINDOW:] - prefix[:-WINDOW]
    start = int(windows.argmax())
    peak = float(windows[start])
    return dict(delta=delta, start=start, peak=peak, outside=delta - peak)


def fit_submission(job, *, detail=False):
    y, elements, cifs = job
    scan = setup(y, None)
    rows = tuple(range(len(cifs)))
    species = set()
    labels = []
    for i, (generated, text) in enumerate(cifs):
        structure = Structure.from_str(text, fmt="cif")
        if not structure.is_ordered:
            raise ValueError("requires ordered structures")
        species.update(structure.symbol_set)
        labels.append(dict(formula=structure.composition.reduced_formula, generated=generated))
        scan.peaks[i] = pxrd_cpu.bragg(
            bytes(structure.atomic_numbers),
            np.asarray(structure.frac_coords, dtype="<f8").tobytes(),
            np.asarray(structure.lattice.matrix, dtype="<f8").tobytes(),
            0.0,
        )
    if not species <= elements:
        raise ValueError("unexpected element in submission")
    candidates = []
    for split in (False, True):
        h = scan.refine(rows, Response(split, 0.1), broad=True)
        candidates.append(scan.polish(rows, h, steps=4))
    fit = min(candidates, key=lambda f: f.dev + prior(f.shape))
    amplitudes = fit.amplitudes
    removed = [without(scan, fit, i) for i in rows]
    drops = [evidence(scan.y, scan.counts, fit.mean, v) for v in removed]
    weak = min(rows, key=lambda i: drops[i]["delta"])
    result = dict(
        depth=len(rows),
        generated=any(g for g, _ in cifs),
        covered=species == elements,
        active=fit.active,
        scaled=fit.dev / len(y),
        relative=float(amplitudes.min() / max(1.0e-12, amplitudes.max())),
        weak=weak,
        response=fit.shape._asdict(),
        amplitudes=amplitudes.tolist(),
        drops=drops,
    )
    if not detail:
        return result
    parts = scan.design(rows, fit.shape)
    parts *= (amplitudes / np.maximum(parts.max(axis=1), 1.0e-12))[:, None]
    if not np.allclose(fit.background + parts.sum(axis=0), fit.mean, atol=1.0e-10, rtol=1.0e-10):
        raise ValueError("rendered components do not add up")
    return result, labels, np.vstack([scan.y, fit.mean, fit.background, parts, removed])


def strata(record):
    code = "generated" if record["generated"] else "public"
    height = (
        "single" if record["depth"] == 1 else ("faint" if record["relative"] < 0.1 else "other")
    )
    return f"{record['depth']}-{code}-{height}"


def examples(records):
    bins = defaultdict(list)
    for i, record in enumerate(records):
        bins[strata(record)].append((record["scaled"], i))
    return {key: sorted(values)[(len(values) - 1) // 2][1] for key, values in sorted(bins.items())}


def run_study(inputs, archive, expected, path, workers):
    if path.exists() or path.is_symlink() or workers < 1:
        raise ValueError("expected a fresh result and positive worker count")
    ids, jobs = load(inputs, archive, expected)
    start = time.monotonic()
    rows = []
    with Pool(workers, initializer=init) as pool:
        for record in pool.imap(fit_submission, jobs, chunksize=4):
            rows.append(record)
            if len(rows) % 100 == 0 or len(rows) == 4:
                print(len(rows), round(time.monotonic() - start, 1), flush=True)
    selected = examples(rows)
    body = dict(inputs=INPUTS, archive=expected, ids=ids, records=rows, examples=selected)
    raw = json.dumps(body, allow_nan=False, separators=(",", ":"))
    with path.open("x") as writer:
        writer.write(raw)
    print(dict(Counter(map(strata, rows))), digest(path))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("archive", type=Path)
    p.add_argument("expected")
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    run_study(args.inputs, args.archive, args.expected, args.output, args.workers)
