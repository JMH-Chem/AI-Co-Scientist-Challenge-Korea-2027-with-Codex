"""Generate a formula-disjoint test of one missing monoclinic public phase."""

import argparse
import json
from collections import Counter
from contextlib import chdir, closing
from pathlib import Path

import numpy as np

from pxrd.expand import layer
from pxrd.expand.sparse import INDEX
from pxrd.library import connect
from pxrd.refit import holdout_draw as prior
from pxrd.refit import novelty, transfer, weak_pairs
from pxrd.refit.lineup import digest
from pxrd.search import feature_draw

SEED = 20761222
SIZE = 600
PREVIOUS = 53212
NEEDED = (720, 480)
DEPTHS = {"common": (60, 20, 20, 20), "missing": (240, 80, 80, 80)}


def sid(i):
    return f"oblique-{i:04}"


def exclude(x, used, path, pin):
    """Only a pinned list of public origin rows, no prior scores or inputs."""
    if digest(path) != pin:
        raise ValueError("unexpected public holdout row list")
    cases = json.loads(path.read_bytes())
    rows = [i for case in cases for i in case]
    if (
        len(used) != prior.PRIOR
        or len(cases) != prior.SIZE
        or len(rows) != prior.NROWS
        or len(set(rows)) != prior.NROWS
        or any(type(i) is not int or not 0 <= i < prior.X_SIZE for i in rows)
    ):
        raise ValueError("inconsistent prior public draw")
    formulas = {feature_draw.record(x, i)[0] for i in rows}
    if len(formulas | used) != PREVIOUS or formulas & used:
        raise ValueError("duplicate public formula")
    return used | formulas


def catalogue(x, j, spans, excluded, rng):
    used = set(excluded)
    symbols, labels = {}, {}
    for missing, needed in enumerate(NEEDED):
        groups, sources = Counter(), Counter()
        for row, source, formula, elements, group, name in novelty.available(
            x, j, spans, used, rng, missing=bool(missing), monoclinic=True
        ):
            if groups[group] >= novelty.CAP:
                continue
            if (
                formula in used
                or row in symbols
                or (name != "common") != bool(missing)
                or (missing and not 3 <= group[0] <= 15)
            ):
                raise ValueError("invalid public candidate")
            used.add(formula)
            symbols[row] = elements
            labels[row] = name
            groups[group] += 1
            sources[source] += 1
            if sources.total() == needed:
                break
        else:
            raise ValueError("insufficient public structures for the prescribed design")
        print("pool", missing, len(groups), max(groups.values()), dict(sources), flush=True)
    return symbols, labels


def validate(cases, markers):
    sizes, used = Counter(), set()
    for case, name in zip(cases, markers, strict=True):
        if not 1 <= len(case) <= 4 or name not in novelty.GROUPS:
            raise ValueError("invalid mixture")
        for row in case:
            if (
                row in used
                or type(row) is not int
                or not (
                    transfer.START <= row < transfer.END or novelty.PREFIX <= row < prior.X_SIZE
                )
            ):
                raise ValueError("duplicate or invalid row")
            used.add(row)
        if sum(i >= novelty.PREFIX for i in case) != int(name != "common"):
            raise ValueError("wrong number of unavailable phases")
        sizes["common" if name == "common" else "missing", len(case)] += 1
    expected = {(g, d): n for g, counts in DEPTHS.items() for d, n in enumerate(counts, 1)}
    if sizes != expected or len(used) != sum(NEEDED):
        raise ValueError("incomplete oblique study")


def layout(labels, rng):
    pools = ([i for i in labels if i < novelty.PREFIX], [i for i in labels if i >= novelty.PREFIX])
    if tuple(map(len, pools)) != NEEDED:
        raise ValueError("wrong source sizes")
    common, hidden = (iter(rng.permutation(pool).tolist()) for pool in pools)
    data = []
    for kind, counts in DEPTHS.items():
        for depth, n in enumerate(counts, 1):
            for _ in range(n):
                anchor = next(common if kind == "common" else hidden)
                case = [anchor] + [next(common) for _ in range(depth - 1)]
                rng.shuffle(case)
                data.append((case, labels[anchor]))
    rng.shuffle(data)
    cases, markers = zip(*data, strict=True)
    validate(cases, markers)
    return list(cases), list(markers)


def generate(folder, extra_pin, prior_pin, workers):
    if workers < 1 or folder.exists() or folder.is_symlink():
        raise ValueError("need a fresh directory")
    feature_draw.verify_bank()
    prior.check_catalogue(Path("jdb"), novelty.J_HASH)
    prior.check_catalogue(Path("xdb"), weak_pairs.X)
    with closing(connect()) as db:
        used = prior.exclusion(db, Path("extra-trial/cases.json"), extra_pin)
    rng = np.random.default_rng(SEED)
    with chdir("xdb"):
        spans = np.memmap("spans.bin", mode="r", dtype=INDEX)
        if len(spans) != prior.X_SIZE:
            raise ValueError("unexpected public X row count")
        with closing(connect()) as x, closing(layer.open_bank(Path("../jdb"))) as j:
            excluded = exclude(x, used, Path("../holdout/cases.json"), prior_pin)
            print("excluded formulas", len(excluded), flush=True)
            symbols, labels = catalogue(x, j, spans, excluded, rng)
            cases, markers = layout(labels, rng)
            formulas = {feature_draw.record(x, i)[0] for i in symbols}
            if len(formulas) != sum(NEEDED) or formulas & excluded:
                raise ValueError("overlapping or repeated public formula")
        transfer.write_draw(folder, workers, cases, symbols, SEED, sid, labels=markers, size=SIZE)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("extra", help="SHA-256 of extra-trial/cases.json")
    p.add_argument("prior", help="SHA-256 of holdout/cases.json")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    generate(args.folder.resolve(), args.extra, args.prior, args.workers)
