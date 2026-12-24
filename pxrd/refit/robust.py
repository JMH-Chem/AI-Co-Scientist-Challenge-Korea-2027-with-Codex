"""Estimate count after training with paired complete and missing-source examples."""

import argparse
import json
from pathlib import Path

import lightgbm as lgb
import numpy as np
from sklearn.ensemble import ExtraTreesClassifier

from pxrd.refit.select import features, read, valid

SEED = 20261229


def matrix(path, ids=None):
    table = read(path)
    order = list(table) if ids is None else ids
    if set(order) != set(table):
        raise ValueError("different training observations")
    x = np.stack([features(table[s]) for s in order])
    return x


def train(complete, withheld, manifest):
    if manifest.name != "train.json":
        raise ValueError("only synthetic training records")
    truth = json.loads(manifest.read_text())
    keys = [f"train-{i:05}" for i in range(len(truth))]
    full, partial = matrix(complete, keys), matrix(withheld, keys)
    x = np.vstack([full, partial])
    y = np.tile([len(t) - 1 for t in truth], 2)
    # Same source rows in each pair, same split. Each clean case receives
    # three times the weight of its missing-source counterpart.
    w = np.repeat([1.5, 0.5], len(keys))
    et = ExtraTreesClassifier(
        n_estimators=480, min_samples_leaf=2, max_features=0.25, random_state=SEED, n_jobs=1
    ).fit(x, y, sample_weight=w)
    gb = lgb.LGBMClassifier(
        n_estimators=175,
        max_depth=6,
        num_leaves=19,
        learning_rate=0.047,
        min_child_samples=20,
        colsample_bytree=0.75,
        reg_lambda=1.2,
        random_state=SEED,
        n_jobs=1,
        force_col_wise=True,
        deterministic=True,
        verbosity=-1,
    ).fit(x, y, sample_weight=w)
    return et, gb


def blend(a, b, clean, q):
    mean = 0.5 * (a + b)
    # The clean selector is most reliable at noise-level deviance. Transition
    # gradually to the missing-source model as incompatibility increases.
    dev = min(q["levels"][j]["dev"] for j in valid(q["levels"])) / 8501
    weight = np.clip((dev - 1.06) / 0.18, 0, 1)
    return {"tree": a, "boost": b, "robust": mean, "gated": (1 - weight) * clean + weight * mean}


def predict(models, source, original, output):
    et, gb = models
    table = read(source)
    prior = read(original)
    if table.keys() != prior.keys():
        raise ValueError("probability and fit mismatch")
    x = np.stack([features(q) for q in table.values()])
    with output.open("x") as f, output.with_suffix(".probs").open("x") as p:
        for (sid, q), a, b in zip(
            table.items(), et.predict_proba(x), gb.booster_.predict(x, num_threads=1)
        ):
            ps = blend(a, b, np.asarray(prior[sid]["mixed"]), q)
            allowed = valid(q["levels"])
            chosen = {
                m: q["levels"][max(allowed, key=lambda j: probs[j])]["rows"]
                for m, probs in ps.items()
            }
            print(json.dumps([sid, chosen], allow_nan=False, separators=(",", ":")), file=f)
            print(
                json.dumps(
                    [sid, {m: prob.tolist() for m, prob in ps.items()}],
                    allow_nan=False,
                    separators=(",", ":"),
                ),
                file=p,
            )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("complete", type=Path)
    parser.add_argument("withheld", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument(
        "--predict",
        nargs=3,
        action="append",
        metavar=("FITS", "PROBS", "OUTPUT"),
        type=Path,
        required=True,
    )
    args = parser.parse_args()
    models = train(args.complete, args.withheld, args.manifest)
    for source, prior, output in args.predict:
        predict(models, source, prior, output)
        print(output, flush=True)
