"""Generate the newly registered formula-disjoint stress test in one pass.

Run in the original reference *bank* directory. No challenge input or label
is required. The two extended catalogues are read only as public materials.
"""

import argparse
import json
from collections import Counter
from contextlib import chdir, closing
from pathlib import Path

import numpy as np

from pxrd.expand import layer
from pxrd.expand.sparse import INDEX
from pxrd.library import connect
from pxrd.refit import extra_draw, novelty, transfer, weak_pairs
from pxrd.refit.lineup import digest
from pxrd.search import feature_draw

SEED = 20751209
SIZE = 1200
NROWS = 2400
PRIOR = 50812
X_SIZE = 5957584
NEEDED = {"common": 1440, "related": 480, "unseen": 480}
COUNTS = {"common": (120, 40, 40, 40), "related": (240, 80, 80, 80), "unseen": (240, 80, 80, 80)}
EXPECTED = {(g, k): n for g in novelty.GROUPS for k, n in enumerate(COUNTS[g], 1)}


def sid(i):
    return f"held-{i:04}"


def exclusion(db, path, pin):
    used, _ = extra_draw.exclude(db)
    if digest(path) != pin:
        raise ValueError("unexpected extra-phase public source list")
    ids = {i for case in json.loads(path.read_bytes()) for i in case}
    if len(ids) != extra_draw.ROWS or min(ids) < 0 or max(ids) >= feature_draw.BASE:
        raise ValueError("wrong set of public formulas")
    more = {feature_draw.record(db, i)[0] for i in ids}
    if used & more or len(used | more) != PRIOR:
        raise ValueError("duplicate public formulas across trials")
    return used | more


def validate(cases, labels, *, half=False):
    counts = Counter()
    unique = set()
    for case, label in zip(cases, labels, strict=True):
        if label not in COUNTS or not 1 <= len(case) <= 4:
            raise ValueError("unexpected mixture")
        if sum(i >= novelty.PREFIX for i in case) != int(label != "common"):
            raise ValueError("incorrect number of unavailable phases")
        for i in case:
            if (
                type(i) is not int
                or i in unique
                or not (transfer.START <= i < transfer.END or novelty.PREFIX <= i < X_SIZE)
            ):
                raise ValueError("duplicate or ineligible public row")
            unique.add(i)
        counts[label, len(case)] += 1
    factor = 2 if half else 1
    if counts != {k: v // factor for k, v in EXPECTED.items()} or len(unique) != NROWS // factor:
        raise ValueError("incomplete strata")


def layout(catalogue, rng, *, half=False):
    factor = 2 if half else 1
    expected = {k: n // factor for k, n in NEEDED.items()}
    if {name: len(rows) for name, rows in catalogue.items()} != expected:
        raise ValueError("wrong catalogue sizes")
    source = {
        name: iter(rng.permutation(list(catalogue[name])).tolist()) for name in novelty.GROUPS
    }
    entries = []
    for name in novelty.GROUPS:
        for depth, n in enumerate(COUNTS[name], 1):
            for _ in range(n // factor):
                rows = [next(source[name])] + [next(source["common"]) for _ in range(depth - 1)]
                rng.shuffle(rows)
                entries.append((rows, name))
    rng.shuffle(entries)
    cases, labels = zip(*entries, strict=True)
    validate(cases, labels, half=half)
    return list(cases), list(labels)


def check_catalogue(path, pin):
    manifest = path / "union.sha256"
    if digest(manifest) != pin:
        raise ValueError("unexpected bank")
    for row in manifest.read_text().splitlines():
        checksum, name = row.split("  ")
        if digest(path / name) != checksum:
            raise ValueError("changed public catalogue")


def generate(path, pin, workers):
    folder = path.resolve()
    if workers < 1 or folder.exists():
        raise ValueError("expected a new trial path")
    feature_draw.verify_bank()
    check_catalogue(Path("jdb"), novelty.J_HASH)
    check_catalogue(Path("xdb"), weak_pairs.X)
    with closing(connect()) as base:
        excluded = exclusion(base, Path("extra-trial/cases.json"), pin)
    print("excluded formulas", len(excluded), flush=True)
    rng = np.random.default_rng(SEED)
    with chdir("xdb"):
        spans = np.memmap("spans.bin", mode="r", dtype=INDEX)
        if len(spans) != X_SIZE:
            raise ValueError("unexpected public X row count")
        with closing(connect()) as x, closing(layer.open_bank(Path("../jdb"))) as j:
            catalogue = novelty.draw(x, j, spans, excluded, rng, needed=NEEDED)
            cases, labels = layout(catalogue, rng)
            symbols = {i: item for rows in catalogue.values() for i, item in rows.items()}
            formulas = {feature_draw.record(x, i)[0] for i in symbols}
            if len(formulas) != NROWS or formulas & excluded:
                raise ValueError("observed overlap or repeated formulas")
        transfer.write_draw(folder, workers, cases, symbols, SEED, sid, labels=labels, size=SIZE)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("previous_public_rows_sha")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    generate(args.folder, args.previous_public_rows_sha, args.workers)
