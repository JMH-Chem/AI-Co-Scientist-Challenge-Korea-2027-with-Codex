"""Two intensities for each of 600 new, composition-disjoint PXRD mixtures."""

import argparse
import json
from contextlib import chdir, closing
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.common import WAVELENGTH
from pxrd.expand import layer
from pxrd.expand.sparse import INDEX
from pxrd.library import connect
from pxrd.refit import holdout_draw as prior
from pxrd.refit import independent, novelty, oblique_draw, transfer, weak_pairs
from pxrd.refit.lineup import digest
from pxrd.search import feature_draw

SEED = 20770429
PREVIOUS = 54412
COUNTS = (400, 6400)
SIZE = 600
NEEDED = {"common": 720, "related": 240, "unseen": 240}


def sid(i):
    return f"counting-{i:04}"


def exclude(x, previous, path, pin):
    if len(previous) != oblique_draw.PREVIOUS or digest(path) != pin:
        raise ValueError("unexpected prior public source list")
    cases = json.loads(path.read_bytes())
    rows = [i for case in cases for i in case]
    if (
        len(cases) != oblique_draw.SIZE
        or len(rows) != sum(oblique_draw.NEEDED)
        or len(set(rows)) != len(rows)
        or any(type(i) is not int or not 0 <= i < prior.X_SIZE for i in rows)
    ):
        raise ValueError("unexpected prior public rows")
    formulas = {feature_draw.record(x, i)[0] for i in rows}
    used = previous | formulas
    if len(used) != PREVIOUS or previous & formulas:
        raise ValueError("overlapping prior formulas")
    return used


def sample(job):
    index, rows = job
    signal, settings = independent.expectation(np.random.default_rng((SEED + 1, index)), rows)
    if signal.shape != (8501,) or not np.isfinite(signal).all() or min(signal) < 0:
        raise ValueError("invalid mean")
    pair = []
    for exposure in COUNTS:
        observed = np.random.default_rng((SEED + 2, index, exposure)).poisson(signal * exposure)
        if not observed.max():
            raise ValueError("empty measurement")
        pair.append(((observed / observed.max()).astype("f"), dict(settings, counts=exposure)))
    if np.array_equal(pair[0][0], pair[1][0]):
        raise ValueError("duplicated measurement")
    return pair


def order():
    values = [(idx, count) for idx in range(SIZE) for count in COUNTS]
    np.random.default_rng(SEED + 3).shuffle(values)
    return values


def match_pairs(cases, markers, pairs):
    """Return the two anonymous observation positions per source mixture."""
    if pairs != [list(entry) for entry in order()] or any(
        type(i) is not int for pair in pairs for i in pair
    ):
        raise ValueError("invalid measurement order")
    positions = [dict() for _ in range(SIZE)]
    for i, (j, c) in enumerate(pairs):
        positions[j][c] = i
    if len(cases) != len(pairs) or len(markers) != len(pairs):
        raise ValueError("unmatched observations")
    paired, unique, labels = [], [], []
    for pos in positions:
        low, high = (pos[k] for k in COUNTS)
        rows, marker = cases[low], markers[low]
        if cases[high] != rows or markers[high] != marker:
            raise ValueError("different source mixtures or relative intensities")
        novelty.groups_for(rows, marker)
        paired.append((low, high))
        unique.append(rows)
        labels.append(marker[0])
    prior.validate(unique, labels, half=True)
    return paired


def write(folder, cases, labels, symbols, workers):
    with Pool(workers, initializer=independent.initialize) as pool:
        measures = []
        for i, data in enumerate(pool.imap(sample, enumerate(cases), chunksize=2), 1):
            measures.append(data)
            if i % 100 == 0:
                print("pairs", i, flush=True)
    samples, rows, data, groups = [], [], [], []
    pairs = [list(item) for item in order()]
    for i, (j, count) in enumerate(pairs):
        rows.append(cases[j])
        data.append(measures[j][COUNTS.index(count)])
        groups.append(labels[j])
        samples.append(
            dict(
                sample_id=sid(i),
                elements=sorted(set().union(*(symbols[k] for k in cases[j]))),
                wavelength_angstrom=WAVELENGTH,
            )
        )
    match_pairs(rows, [(g, d["height"]) for g, (_, d) in zip(groups, data, strict=True)], pairs)
    transfer.store_draw(folder, rows, samples, data, size=2 * SIZE, labels=groups, pairs=pairs)


def generate(folder, extra, held, oblique, workers, *, regimes=None):
    if workers < 1 or folder.exists() or folder.is_symlink():
        raise ValueError("expected a fresh folder and positive workers")
    feature_draw.verify_bank()
    prior.check_catalogue(Path("jdb"), novelty.J_HASH)
    prior.check_catalogue(Path("xdb"), weak_pairs.X)
    with closing(connect()) as base:
        used = prior.exclusion(base, Path("extra-trial/cases.json"), extra)
    if regimes is not None:
        from pxrd.refit import regimes_draw

    rng = np.random.default_rng(SEED if regimes is None else regimes_draw.SEED)
    with chdir("xdb"):
        spans = np.memmap("spans.bin", mode="r", dtype=INDEX)
        if len(spans) != prior.X_SIZE:
            raise ValueError("wrong public bank size")
        with closing(connect()) as x, closing(layer.open_bank(Path("../jdb"))) as j:
            used = oblique_draw.exclude(x, used, Path("../holdout/cases.json"), held)
            used = exclude(x, used, Path("../oblique/cases.json"), oblique)
            if regimes is not None:
                used = regimes_draw.exclude(x, used, Path("../counting/cases.json"), regimes)
            print("excluded formulas", len(used), flush=True)
            catalogue = novelty.draw(x, j, spans, used, rng, needed=NEEDED)
            cases, labels = prior.layout(catalogue, rng, half=True)
            symbols = {i: el for group in catalogue.values() for i, el in group.items()}
            formulas = {feature_draw.record(x, i)[0] for i in symbols}
            if len(formulas) != sum(NEEDED.values()) or formulas & used:
                raise ValueError("reused formula")
        if regimes is None:
            write(folder, cases, labels, symbols, workers)
        else:
            transfer.write_draw(
                folder,
                workers,
                cases,
                symbols,
                regimes_draw.SEED,
                regimes_draw.sid,
                labels=labels,
                size=SIZE,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    for name in ("extra", "held", "oblique"):
        parser.add_argument(name, help=f"SHA-256 of prior {name} cases.json")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    generate(args.folder.absolute(), args.extra, args.held, args.oblique, args.workers)
