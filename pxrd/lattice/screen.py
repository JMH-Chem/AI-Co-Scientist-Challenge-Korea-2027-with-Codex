"""Apply the frozen synthetic lattice ranker to public metadata, locally."""

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import lightgbm as lgb
import numpy as np

from pxrd.expand.sparse import Pool as ChemicalPool
from pxrd.lattice.index import Atlas, probes
from pxrd.lattice.model import read_shapes, scores
from pxrd.library import SYMBOL
from pxrd.refit import run as fit_run
from pxrd.refit.run import read
from pxrd.refit.select import read as read_jsonl


def worker(i):
    shape, counts = settings[i]
    rows = pool[i]
    if not len(rows):
        return rows, np.empty(0, "f")

    def predict(curve, h):
        features = atlas.describe(rows, probes(curve, h, counts))
        score = scores(model, features, arity[groups[rows]], len(elements[i]), h)
        score[features[:, 0] == 0] = -np.inf
        return score

    score = predict(observed[i], shape)
    if pairs:
        from pxrd.lattice.residual import residual

        sample, chosen = pairs[i]
        rest, h = residual(observed[i], sample, chosen, fit_run.db)
        score = np.maximum(score, predict(rest, h))

    choice = np.argsort(-score, kind="stable")[:keep]
    return rows[choice], score[choice]


def run(folder, path, fit_path, inputs, k, workers, predictions=None):
    global atlas, model, arity, pool, observed, elements, settings, groups, keep, pairs
    keep = k
    model = lgb.Booster(model_file=str(path))
    ids, elements, observed = read(inputs)
    settings = read_shapes(fit_path, ids)
    pairs = []
    if predictions:
        fits = read_jsonl(fit_path)
        choices = read_jsonl(predictions)
        if choices.keys() != fits.keys():
            raise ValueError("missing original predictions")
        pairs = [(fits[sid], choices[sid]["mixed"]) for sid in ids]
        for sample, chosen in pairs:
            if not chosen or chosen != sample["levels"][len(chosen) - 1]["rows"]:
                raise ValueError("predictions must use the original frozen fits")
    atlas = Atlas(folder)
    with np.load(folder / "keys.npz") as keys:
        groups = keys["groups"]
    if len(groups) != len(atlas.spans):
        raise ValueError("metadata index size")
    labels = [
        frozenset(SYMBOL[z] for z in g) for g in json.loads((folder / "chemistry.json").read_text())
    ]
    arity = np.array(list(map(len, labels)), dtype="f")
    pool = ChemicalPool(groups, labels, elements)
    index = np.full((len(ids), k), -1, dtype="i")
    values = np.full((len(ids), k), -np.inf, dtype="f")
    start = time.monotonic()
    with Pool(workers, initializer=fit_run.startup if pairs else None) as processes:
        for j, (rows, score) in enumerate(processes.imap(worker, range(len(ids)), chunksize=4)):
            index[j, : len(rows)] = rows
            values[j, : len(rows)] = score
    filename = "combined.npz" if pairs else "scores.npz"
    with (folder / filename).open("xb") as f:
        np.savez_compressed(f, index=index, values=values, sample_ids=ids)
    print(
        "lattices",
        len(groups),
        "comparisons",
        sum(pool.counts()),
        "seconds",
        round(time.monotonic() - start, 1),
        flush=True,
    )


def merge(folders, limit, combined=False):
    """Keep the top public NOMAD IDs per input, independent of paging granularity."""
    last = None
    names = None
    winners = totals = None
    for directory in folders:
        info = json.loads((directory / "origin.json").read_text())
        if last is not None and info["begin"] != last:
            raise ValueError("nonconsecutive public pages")
        last = info["end"]
        with np.load(directory / "keys.npz") as data:
            entry = data["ids"]
        with np.load(directory / ("combined.npz" if combined else "scores.npz")) as d:
            ids = d["sample_ids"]
            if names is None:
                names = ids
            elif not np.array_equal(names, ids):
                raise ValueError("input order changed")
            ix = d["index"]
            if ix.shape[1] < limit:
                raise ValueError("insufficient per-chunk width")
            selected = entry[np.maximum(ix, 0)]
            score = d["values"]
            selected[~np.isfinite(score)] = b""
        if winners is not None:
            selected = np.column_stack([winners, selected])
            score = np.column_stack([totals, score])
        ix = np.lexsort((selected, -score), axis=1)[:, :limit]
        winners = np.take_along_axis(selected, ix, axis=1)
        totals = np.take_along_axis(score, ix, axis=1)
    return names, winners, totals


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("model", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("folder", type=Path)
    p.add_argument("--inputs", type=Path, default=Path("pxrd-challenge/inputs"))
    p.add_argument(
        "--predictions", type=Path, help="Add a second pass on a foreground-subtracted observation"
    )
    p.add_argument("--keep", type=int, default=256)
    p.add_argument("--workers", type=int, default=3)
    a = p.parse_args()
    run(a.folder, a.model, a.fits, a.inputs, a.keep, a.workers, a.predictions)
