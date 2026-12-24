"""Check lattice retrieval after one phase is hidden from the public fit bank."""

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import lightgbm as lgb
import numpy as np

from pxrd.expand.sparse import load
from pxrd.lattice.index import Atlas, observed_shape, probes
from pxrd.lattice.model import scores
from pxrd.refit import run
from pxrd.refit.fit import Scan
from pxrd.refit.profile import Shape
from pxrd.refit.select import read
from pxrd.refit.withhold import omit


def residual(y, record, chosen, db):
    """Subtract most of the fitted foreground. No intensity is subtracted from the background."""
    scan = Scan(y, db)
    item = record["levels"][len(chosen) - 1]
    shape = Shape(item["split"], item["width"])
    fit = scan.fit(tuple(chosen), shape)
    clean = np.maximum(0, y - 0.90 * (fit.mean - fit.background))
    return clean, shape


def worker(i):
    record = fits[ids[i]]
    selected = choices[ids[i]]["mixed"]
    y = observed[i]
    clean, shape = residual(y, record, selected, run.db)
    primary = observed_shape(record)
    other = Shape(not primary.split, record["initial"][2])
    rows = candidate_pool[i]

    def predict(curve, h):
        p = probes(curve, h, record["counts"])
        features = atlas.describe(rows, p)
        return scores(model, features, arity[bank.groups[rows]], len(elements[i]), h)

    raw = predict(y, primary)
    rest = predict(clean, shape)
    secondary = predict(y, other)
    # Labels enter only after all three score arrays have been computed.
    hit = np.searchsorted(rows, removed[i])
    if rows[hit] != removed[i]:
        raise ValueError("source lattice not indexed")
    combined = np.maximum(raw, rest)
    values = [raw, rest, secondary, combined, np.maximum(secondary, combined)]
    return [[1 + int((s > s[hit]).sum()), float(s[hit])] for s in values]


def summarize(rows):
    a = np.array(rows)
    result = {}
    for j, name in enumerate(("original", "residual", "alternate", "either", "all")):
        rank = a[:, j, 0]
        score = a[:, j, 1]
        result[name] = {
            "ranks": {k: int((rank <= k).sum()) for k in (5, 10, 20, 40, 80, 160, 256)},
            "logits": {t: int((score >= t).sum()) for t in (-8, -6, -4, -3, -2, -1, 0, 1, 2)},
        }
    return result


def main(args):
    global \
        ids, \
        observed, \
        elements, \
        fits, \
        choices, \
        candidate_pool, \
        bank, \
        arity, \
        atlas, \
        model, \
        removed
    ids, elements, observed = run.read(args.directory / args.name)
    labels = json.loads((args.directory / (args.name + ".json")).read_text())
    if ids != [f"{args.name}-{i:05}" for i in range(len(labels))]:
        raise ValueError("synthetic split only")
    removed = omit(labels)
    fits = read(args.fits)
    choices = read(args.predictions)
    for sid, excluded in zip(ids, removed):
        if any(excluded in level["rows"] for level in fits[sid]["levels"]):
            raise ValueError("masked source appears in fit")
    _, _, candidate_pool, bank = load(elements)
    arity = np.array(list(map(len, candidate_pool.labels)), dtype="f")
    model = lgb.Booster(model_file=str(args.model))
    atlas = Atlas(args.atlas)
    start = time.monotonic()
    rows = []
    with Pool(args.workers, initializer=run.startup) as pool:
        for j, result in enumerate(pool.imap(worker, range(len(ids)), chunksize=4), 1):
            rows.append(result)
            if j % 200 == 0:
                print(j, round(time.monotonic() - start, 1), flush=True)
    n = np.array(list(map(len, labels)))
    print(
        json.dumps(
            {
                "all": summarize(rows),
                "single": summarize(np.array(rows)[n == 1]),
                "multiple": summarize(np.array(rows)[n > 1]),
            }
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    p.add_argument("name", choices=("tune", "test"))
    p.add_argument("fits", type=Path)
    p.add_argument("predictions", type=Path)
    p.add_argument("atlas", type=Path)
    p.add_argument("model", type=Path)
    p.add_argument("--workers", type=int, default=2)
    main(p.parse_args())
