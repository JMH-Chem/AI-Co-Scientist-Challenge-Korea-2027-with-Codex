"""Post-score aggregate overlap with NOMAD formula/volume metadata.

No record identifiers, candidate lists or observations leave this module.
A volume coincidence is neither a phase match nor a source attribution.
"""

import argparse
import json
import re
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.expand import audit
from pxrd.lattice.public import Z
from pxrd.lattice.transfer import COLUMNS_DTYPE, MAX_SPECIES
from pxrd.prototypes.report import validate
from pxrd.refit import partial
from pxrd.refit.lineup import check
from pxrd.report import read

CUTS = {"tight": 2e-6, "near": 2e-4, "loose": 2e-3}
SHIFTS = np.array([0.0, -0.024, -0.012, 0.012, 0.024])


def codes(z, counts):
    if z.shape != counts.shape or z.ndim != 2 or z.shape[1] != MAX_SPECIES:
        raise ValueError("invalid abundance arrays")
    if np.any((z == 0) != (counts == 0)) or np.any(counts.max(axis=1) == 0):
        raise ValueError("invalid species padding")
    reduced = counts // np.gcd.reduce(counts, axis=1)[:, None]
    packed = np.ascontiguousarray(np.column_stack([z, reduced]), dtype="<u2")
    return packed.view(np.dtype((np.void, packed.strides[0]))).ravel()


def signature(cell):
    symbols = Counter(s.specie.symbol for s in cell)
    if len(symbols) > MAX_SPECIES or any(s not in Z for s in symbols):
        return None
    z = np.zeros((1, MAX_SPECIES), dtype="u1")
    counts = np.zeros(z.shape, dtype="<u2")
    for j, (symbol, n) in enumerate(sorted(symbols.items())):
        z[0, j] = Z[symbol]
        counts[0, j] = n
    return codes(z, counts)[0].tobytes()


def catalogue(data):
    """Discard public IDs and lattice orientations. Retain no crosswalk."""
    if data.dtype != COLUMNS_DTYPE:
        raise ValueError("expected NOMAD transfer metadata")
    parts = []
    values = []
    for start in range(0, len(data), 32768):
        block = data[start : start + 32768]
        x = block["lengths_angles"]
        m = np.cos(x[:, 3:])
        gram = 1 + 2 * m.prod(axis=1) - (m * m).sum(axis=1)
        v = np.prod(x[:, :3] * 1e10, axis=1) * np.sqrt(gram) / block["counts"].sum(axis=1)
        if not np.isfinite(v).all() or v.min() <= 0:
            raise ValueError("invalid public volumes")
        values.append(np.log(v))
        parts.append(codes(block["z"], block["counts"]))
    keys = np.concatenate(parts)
    values = np.concatenate(values)
    order = np.argsort(keys)
    keys = keys[order]
    values = values[order]
    ends = np.flatnonzero(np.r_[True, keys[1:] != keys[:-1], True])
    return {
        keys[start].tobytes(): np.unique(values[start:end]) for start, end in zip(ends, ends[1:])
    }


def coincidences(log_volume, values):
    row = Counter(phases=1)
    if values is None:
        return row
    row["formula"] = 1
    differences = np.min(np.abs(log_volume + SHIFTS[:, None] - values), axis=1)
    for key, bound in CUTS.items():
        row[key] = int(differences[0] <= bound)
        row[key + "_control_total"] = int((differences[1:] <= bound).sum())
    return row


def one(job):
    paths, files, valid = job
    refs = [partial.load(audit.ROOT, path) for path in paths]
    preds = [partial.load(partial.submitted, path) for path in files]
    matrix = [[partial.match(x, y) for y in preds] for x in refs]
    count, _, possible = partial.matching(matrix)
    if valid != (count == len(refs) == len(preds)):
        raise ValueError("official score mismatch")
    stats = {k: Counter() for k in ("present", "absent", "unrecovered_absent")}
    for i, (cell, path) in enumerate(zip(refs, paths)):
        witnessed = any(
            hit and Path(f).name.startswith("union_") for hit, f in zip(matrix[i], files)
        )
        present = witnessed or bool(audit.find_matches([path])[0][0])
        tests = coincidences(np.log(cell.volume / len(cell)), volumes.get(signature(cell)))
        stats["present" if present else "absent"].update(tests)
        if not present and i not in possible:
            stats["unrecovered_absent"].update(tests)
    return stats


def report(reference, submission, metadata, workers=1):
    global volumes
    if not re.fullmatch("[a-zA-Z0-9_-]+", submission):
        raise ValueError("invalid submission")
    folder = Path("runs") / submission
    check(Path("."), submission, submission)
    labels = read(reference / "target.json")
    predictions = read(folder / "predictions.json")
    score = read(Path(submission + "-results.json"))
    validate({k: len(v) for k, v in labels.items()}, predictions, score)
    tasks = [(v, predictions[k], score["samples"][k]) for k, v in labels.items()]
    data = np.load(metadata, mmap_mode="r", allow_pickle=False)
    if len(data) != 1682946:
        raise ValueError("incomplete public metadata")
    volumes = catalogue(data)
    counts = {k: Counter() for k in ("present", "absent", "unrecovered_absent")}
    with Pool(workers, initializer=partial.init, initargs=(reference, folder)) as pool:
        for item in pool.imap_unordered(one, tasks, chunksize=4):
            for k, v in item.items():
                counts[k].update(v)
    if counts["present"]["phases"] + counts["absent"]["phases"] != 3999:
        raise ValueError("incomplete audit")
    return dict(
        official_correct=score["correct"],
        control_count=len(SHIFTS) - 1,
        tolerance=CUTS,
        totals=counts,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("submission")
    p.add_argument("metadata", type=Path)
    p.add_argument("--workers", type=int, default=1)
    a = p.parse_args()
    print(
        json.dumps(
            report(a.reference, a.submission, a.metadata, a.workers), indent=2, sort_keys=True
        )
    )
