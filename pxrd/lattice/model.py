"""Rank reciprocal lattices using only synthetic supervision and observed peaks."""

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path

import lightgbm as lgb
import numpy as np

from pxrd.expand.sparse import load
from pxrd.lattice.index import Atlas, observed_shape, probes
from pxrd.refit.run import read
from pxrd.search.beam import leaders

SEED = 271829


def features(x, arity, size, shape):
    """Scale selected aggregates by multiplicity and candidate line density."""
    n = x[:, 0]
    z = x[:, 3]
    q = x[:, 7]
    partial = x[:, 15]
    weight = np.sqrt(np.maximum(1, x[:, 2]))
    root = np.sqrt(3.0 + n)
    return np.column_stack(
        [
            x,
            z / root,
            q / root,
            x[:, 10] / weight,
            x[:, 12] / weight,
            x[:, 13] / weight,
            (q - x[:, 25] - x[:, 26]) / root,
            x[:, 17] / root,
            x[:, 20] / root,
            x[:, 18] / root,
            x[:, 21] / root,
            (x[:, 5] - x[:, 6]) / root,
            x[:, 9] / root,
            x[:, 9] / np.maximum(1.0, q),
            q / np.maximum(1.0, z),
            x[:, 18] / np.maximum(1.0, partial),
            x[:, 26] / np.maximum(1, x[:, 25]),
            arity,
            np.full_like(n, size),
            size - arity,
            np.full_like(n, shape.width),
            np.full_like(n, float(shape.split)),
        ]
    ).astype("f", copy=False)


def scores(model, descriptors, arity, count, shape):
    x = features(descriptors, arity, count, shape)
    return model.predict(x, num_threads=1, raw_score=True)


def read_shapes(path, ids):
    found = {}
    with path.open() as f:
        for line in f:
            sid, sample = json.loads(line)
            if sid in found:
                raise ValueError("duplicate fit")
            found[sid] = (observed_shape(sample), sample["counts"])
    if set(ids) != set(found):
        raise ValueError("missing fits")
    return [found[i] for i in ids]


def worker(i):
    shape, counts = settings[i]
    ids = candidates[i]
    probe = probes(observations[i], shape, counts)
    array = atlas.describe(ids, probe)
    x = features(array, arity[bank.groups[ids]], len(elements[i]), shape)
    # Only synthetic labels enter here, after computing candidate features.
    positive = np.searchsorted(ids, truth[i])
    if not np.array_equal(ids[positive], truth[i]):
        raise ValueError("template outside public search bank")
    y = np.zeros(len(x), "i")
    y[positive] = 1
    if training:
        rng = np.random.default_rng((SEED, i))
        hard = [leaders(array[:, j], 20) for j in [29, 30, 31, 18]]
        hard.append(leaders(array[:, 7] / np.sqrt(3 + array[:, 0]), 24))
        random = rng.choice(len(x), min(28, len(x)), replace=False)
        choice = np.unique(np.concatenate([positive, *hard, random]))
        return x[choice], y[choice]
    pred = model.predict(x, num_threads=1, raw_score=True)
    ranks = []
    for score in (array[:, 30], array[:, 29], pred):
        order = np.argsort(-score, kind="stable")
        ranks.append((np.flatnonzero(y[order]) + 1).tolist())
    return ranks


def learn(rows, save):
    x, y = [np.concatenate(v) for v in zip(*rows)]
    print("training lattices / positives", len(y), y.sum(), flush=True)
    xgb = lgb.LGBMClassifier(
        n_estimators=165,
        num_leaves=23,
        learning_rate=0.068,
        max_depth=7,
        min_child_samples=50,
        colsample_bytree=0.85,
        reg_lambda=1.0,
        n_jobs=2,
        random_state=SEED,
        deterministic=True,
        force_col_wise=True,
        verbosity=-1,
    )
    xgb.fit(x, y)
    if save.exists():
        raise FileExistsError(save)
    xgb.booster_.save_model(str(save))


def summary(rows):
    output = {}
    for label, record in zip(("peak", "multiplicity", "learned"), zip(*rows)):
        all_ranks = np.array(sum(record, []))
        worst = np.array([max(r) for r in record])
        output[label] = {
            "scans": len(worst),
            "phases": len(all_ranks),
            "top": {
                str(k): [int((worst <= k).sum()), int((all_ranks <= k).sum())]
                for k in [1, 5, 10, 20, 40, 60, 80, 100, 160, 300, 500]
            },
        }
    return output


def main(args):
    global atlas, settings, candidates, bank, observations, arity, elements, truth, training, model
    training = args.name == "train"
    if not training:
        model = lgb.Booster(model_file=str(args.model))
    ids, elements, observations = read(args.directory / args.name)
    settings = read_shapes(args.fits, ids)
    truth = json.loads((args.directory / (args.name + ".json")).read_text())
    if ids != [f"{args.name}-{i:05}" for i in range(len(truth))]:
        raise ValueError("require synthetic labels in manifest order")
    _, _, candidates, bank = load(elements)
    arity = np.asarray(list(map(len, candidates.labels)), dtype="f")
    atlas = Atlas(args.atlas)
    if len(atlas.spans) != len(bank.spans):
        raise ValueError("input catalogue changed")
    rows = []
    start = time.monotonic()
    with Pool(args.workers) as pool:
        for i, row in enumerate(pool.imap(worker, range(len(ids)), chunksize=4), 1):
            rows.append(row)
            if i % 250 == 0 or i in (1, 50, len(ids)):
                print(i, round(time.monotonic() - start, 1), flush=True)
    if training:
        learn(rows, args.model)
    else:
        print(json.dumps(summary(rows)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    parser.add_argument("name", choices=("train", "tune", "test"))
    parser.add_argument("fits", type=Path)
    parser.add_argument("atlas", type=Path)
    parser.add_argument("model", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    main(parser.parse_args())
