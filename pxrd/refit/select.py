"""Learn phase count from synthetic fit summaries, not row IDs or validation labels."""

import argparse
import json
from pathlib import Path

import numpy as np
from lightgbm import LGBMClassifier
from sklearn.ensemble import ExtraTreesClassifier

SEED = 20261227


def read(path):
    data = {}
    with path.open() as f:
        for line in f:
            sid, values = json.loads(line)
            if sid in data:
                raise ValueError("repeated sample")
            data[sid] = values
    if not data:
        raise ValueError("no observations")
    return data


def valid(levels):
    minimum = min(s["missing"] for s in levels)
    covered = [j for j, s in enumerate(levels) if s["missing"] == minimum]
    return [j for j in covered if levels[j]["active"]] or covered


def physical(q, factor=8.0):
    """Conservative complexity penalty in units of Poisson deviance.

    Penalize free amplitudes, catalogue search and repeated elemental support.
    Scale up when the whole model is a poor description of the measurement.
    """
    levels = q["levels"]
    choices = valid(levels)
    best = min(levels[j]["dev"] for j in choices)
    cost = (2 * np.log(q["candidates"]) + np.log(8501)) * max(best / 8501, 1.0) ** 1.3
    return min(
        choices,
        key=lambda j: levels[j]["dev"] + factor * cost * (j + 1 + 0.4 * levels[j]["overlap"]),
    )


def features(q):
    """Fixed features shared across all splits. Exclude all IDs and simulation metadata."""
    levels = q["levels"]
    reference = min(levels[j]["dev"] for j in valid(levels))
    optimum = min(levels[j]["energy"] for j in valid(levels))
    result = [
        q["elements"],
        np.log(q["candidates"]),
        np.log(q["counts"]),
        q["median"],
        np.log1p(q["signal"]),
        reference / 8501,
        optimum,
    ]
    previous = q["signal"]
    last = 1.0
    for j in range(4):
        if j >= len(levels):
            result.extend([0.0] * 27)
            continue
        s = levels[j]
        dev = s["dev"]
        result.extend(
            [
                1.0,
                s["active"],
                s["missing"],
                s["overlap"],
                s["novel"],
                s["redundant"],
                s["min_elements"],
                s["max_elements"],
                s["width"],
                s["split"],
                s["energy"],
                s["energy"] - optimum,
                last - s["energy"],
                dev / 8501,
                dev - reference,
                previous - dev,
                (previous - dev) / max(1.0, dev / 8501),
                min(s["height"]),
                max(s["height"]),
                s["min_height"],
                s["balance"],
                np.log1p(min(s["drop"])),
                np.log1p(max(s["drop"])),
                s["positive"],
                s["negative"],
                s["tails"],
                s["baseline"],
            ]
        )
        previous, last = dev, s["energy"]
    if len(result) != 115 or not np.isfinite(result).all():
        raise ValueError("incomplete or nonfinite features")
    return result


def train(fits, manifest):
    # Labels are read only from the dedicated public synthetic training file.
    if manifest.name != "train.json":
        raise ValueError("expected the synthetic training manifest")
    labels = json.loads(manifest.read_text())
    ids = [f"train-{i:05}" for i in range(len(labels))]
    if set(ids) != set(fits):
        raise ValueError("training manifest mismatch")
    x = np.array([features(fits[sid]) for sid in ids])
    y = np.array([len(t) - 1 for t in labels])
    if set(y) != set(range(4)):
        raise ValueError("need scans of all phase counts")
    et = ExtraTreesClassifier(
        n_estimators=400, min_samples_leaf=3, max_features=0.3, random_state=SEED, n_jobs=1
    ).fit(x, y)
    lgb = LGBMClassifier(
        n_estimators=140,
        max_depth=6,
        num_leaves=15,
        learning_rate=0.052,
        min_child_samples=18,
        colsample_bytree=0.7,
        reg_lambda=1.0,
        random_state=SEED,
        n_jobs=1,
        force_col_wise=True,
        deterministic=True,
        verbosity=-1,
    ).fit(x, y)
    return et, lgb


def candidates(q, et, lgb, blend=0.35):
    levels = q["levels"]
    allowed = valid(levels)
    rule = physical(q)
    prior = np.zeros(4)
    prior[rule] = 1
    avg = 0.5 * (et + lgb)
    mixed = (1.0 - blend) * avg + blend * prior
    depths = {
        "physical": rule,
        "extra": max(allowed, key=lambda j: et[j]),
        "lgb": max(allowed, key=lambda j: lgb[j]),
        "mean": max(allowed, key=lambda j: avg[j]),
        "mixed": max(allowed, key=lambda j: mixed[j]),
    }
    rows = {method: levels[j]["rows"] for method, j in depths.items()}
    rows["weighted_ls"] = levels[depths["mixed"]]["wls"]
    return rows, dict(et=et.tolist(), lgb=lgb.tolist(), mixed=mixed.tolist(), rule=rule + 1)


def predict(models, fits, destination, blend=0.35):
    et, lgb = models
    x = np.array([features(q) for q in fits.values()])
    tree = et.predict_proba(x)
    grad = lgb.booster_.predict(x, num_threads=1)
    with destination.open("x") as f, destination.with_suffix(".probs").open("x") as prob:
        for (sid, q), a, b in zip(fits.items(), tree, grad):
            output, ps = candidates(q, a, b, blend)
            for file, payload in [(f, output), (prob, ps)]:
                print(json.dumps([sid, payload], allow_nan=False, separators=(",", ":")), file=file)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("training", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("inputs", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--blend", type=float, default=0.35)
    args = parser.parse_args()
    models = train(read(args.training), args.manifest)
    predict(models, read(args.inputs), args.output, args.blend)
