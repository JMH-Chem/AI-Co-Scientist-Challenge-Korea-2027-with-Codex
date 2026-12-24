"""Synthetic covariate shift using public catalogue releases, never challenge data."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np

from pxrd.expand.sparse import SparseBank
from pxrd.library import connect
from pxrd.prototypes.donors import blocked
from pxrd.refit import faint, simplex
from pxrd.refit.catalogue_gap import BASE, draw

SPLIT = 20520101
SEEDS = dict(tune=20520102, test=20520103)


def omitted():
    prior = [Path(f"split/{k}.json") for k in ("train", *SEEDS)]
    prior.extend(Path(f"../afdb/cross/{k}.json") for k in SEEDS)
    weak = [Path(f"faint/{k}.json") for k in SEEDS]
    forbidden = simplex.exclude(prior, weak, Path("frequency.json"))
    recent = blocked([Path(f"simplex/{k}.json") for k in SEEDS])
    if len(recent) != 5 * faint.SIZE or any(r - 1 in forbidden or r > BASE for r in recent):
        raise ValueError("unexpected overlap with the previous bounded-height study")
    return forbidden | {r - 1 for r in recent}


def strata(db):
    """Equalize the draw rate of public families rather than database rows."""
    groups = np.zeros(BASE, dtype=np.uint8)
    pools = ("alex", "pbe", "mp", "aflow", "oqmd")
    for r, source in db.execute(
        "select id,source from systems where length(numbers) between 32 and 192 and id<=?", (BASE,)
    ):
        for i, name in enumerate(pools, 1):
            if source.startswith(name):
                groups[r - 1] = i
                break
    return groups


def ordering(classes, rng):
    # Random ordering within each stratum; interleave equal ranks in random
    # order. The quota by anonymous family can still bias the final proportions.
    pools = [rng.permutation(np.flatnonzero(classes == i)) for i in range(1, 6)]
    length = min(map(len, pools))
    if not length:
        raise ValueError("empty public stratum")
    matrix = np.stack([v[:length] for v in pools], axis=1)
    return rng.permuted(matrix, axis=1).ravel()


def prepare(folder, workers):
    forbidden = omitted()
    bank = SparseBank()
    if len(bank.groups) != BASE:
        raise ValueError("run inside the base catalogue")
    db = connect()
    try:
        origin = strata(db)
    finally:
        db.close()
    classes = origin.copy()
    chem = json.loads(Path("chemistry.json").read_bytes())
    valid = np.array([len(g) <= 6 for g in chem])[bank.groups] & (bank.spans[:, 1] > 0)
    classes[~valid] = 0
    classes[list(forbidden)] = 0
    rng = np.random.default_rng(SPLIT)
    candidates = ordering(classes, rng)
    print("excluded", len(forbidden), "eligible", np.bincount(classes)[1:].tolist(), flush=True)
    chosen = draw(candidates, forbidden, 5 * faint.SIZE // 2, faint.SIZE // 32, workers)
    folder.mkdir()
    for name, rows in chosen.items():
        if forbidden.intersection(rows) or np.any(classes[rows] == 0):
            raise ValueError("unexpected row selected")
        forbidden.update(rows)
        data = json.dumps(faint.arrange(rows, rng), separators=(",", ":")).encode()
        (folder / f"{name}.json").write_bytes(data)
        print(
            name,
            np.bincount(origin[rows], minlength=6)[1:].tolist(),
            hashlib.sha256(data).hexdigest(),
            flush=True,
        )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--prepare", action="store_true")
    mode.add_argument("--generate", choices=list(SEEDS))
    p.add_argument("--workers", type=int, default=1)
    a = p.parse_args()
    if a.prepare:
        prepare(a.folder, a.workers)
    else:
        faint.generate(
            a.folder, a.generate, a.workers, experiment=(SEEDS[a.generate], simplex.sample)
        )
