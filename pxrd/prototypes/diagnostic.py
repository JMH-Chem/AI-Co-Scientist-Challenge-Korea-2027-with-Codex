"""Measure new cubic indexing for single-phase synthetic observations only."""

import argparse
import json
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.expand import audit
from pxrd.expand.precompute import init
from pxrd.prototypes.cubic import library, search
from pxrd.refit.evaluate import equivalent, records
from pxrd.refit.fit import Scan
from pxrd.refit.profile import Shape
from pxrd.refit.run import read
from pxrd.refit.spectral import Spectrum, record_shape


def structure(model, a):
    z, f, cell = model.vectors(a)
    built = Structure(
        np.frombuffer(cell, "<f8").reshape(3, 3),
        list(z),
        np.frombuffer(f, "<f8").reshape(-1, 3),
    )
    return Structure.from_str(str(CifWriter(built)), fmt="cif")


def startup():
    init()
    audit.setup()


def guess(y, symbols, summary):
    old = summary["levels"][0]
    if len(symbols) > 4 or (
        old["missing"] == 0 and old["dev"] < 8501 * 1.09 and old["positive"] < 8
    ):
        return None
    split, width, other = summary["initial"]
    h = record_shape(old) if "alpha" in old else Shape(old["split"], old["width"])
    scan = Spectrum(y, None) if "alpha" in old else Scan(y, None)
    alternatives = [h]
    if old["split"] == split:
        alternatives.append(Shape(not split, other))
    else:
        alternatives.append(Shape(split, width))
    trials = [
        result for shape in alternatives if (result := search(scan, (), shape, symbols)) is not None
    ]
    return min(trials, key=lambda v: v[0].dev) if trials else None


def evaluate(i):
    prev = fits[ids[i]]
    old = prev["levels"][0]
    trial = guess(observations[i], elements[i], prev)
    # Only now look at labels, in the diagnostic process. No real sample IDs.
    ref = targets[i]
    ok = equivalent(ref)(tuple(old["rows"]))
    record = Counter(total=1, base=int(ok), proposed=int(trial is not None))
    right = False
    if trial is not None:
        fit, model, a = trial
        candidate = structure(model, a)
        right = audit.matcher.fit(audit.parse(ref[0] + 1), candidate)
        record["proposed_hits"] = int(right)
    for name, fraction in (("permissive", 0.0), ("guarded", 0.60), ("strict", 0.90)):
        change = trial is not None and old["dev"] - trial[0].dev > max(
            120.0, fraction * (old["dev"] - 8501.0)
        )
        record[name + "_accepted"] = int(change)
        record[name + "_gain"] = int(change and right and not ok)
        record[name + "_loss"] = int(change and not right and ok)
        record[name + "_ok"] = int(right if change else ok)
    return record


def main(args):
    global ids, elements, observations, fits, targets
    name = args.inputs.name
    ids, elements, observations = read(args.inputs)
    if name not in ("tune", "test") or ids != [f"{name}-{i:05}" for i in range(len(ids))]:
        raise ValueError("synthetic observations only")
    targets = json.loads(args.inputs.with_suffix(".json").read_text())
    fits = records(args.fits, ids)
    if len(targets) != len(ids):
        raise ValueError("synthetic label count")
    print("motifs", dict(Counter(m.arity for m in library())), flush=True)
    take = [i for i, label in enumerate(targets) if len(label) == 1]
    start = time.monotonic()
    stats = Counter()
    with Pool(args.workers, initializer=startup) as pool:
        for j, r in enumerate(pool.imap(evaluate, take, chunksize=5), 1):
            stats.update(r)
            if j % 100 == 0:
                print(j, round(time.monotonic() - start, 1), flush=True)
    print(json.dumps(stats, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("fits", type=Path)
    parser.add_argument("--workers", type=int, default=2)
    main(parser.parse_args())
