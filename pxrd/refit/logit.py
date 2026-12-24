"""Fit a bounded residual logit on grouped, synthetic candidate choices."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

from pxrd.refit.choice import FEATURES, STRUCTURE, select
from pxrd.refit.evaluate import records

TRAINING_DIGEST = "229cfb31c9e4a554eadb3e991f3b275be85391081261acd0fefd0bdbf8db78a6"
RIDGE = 16.0  # Gaussian coefficient prior with standard deviation 0.25.
ARMS = ("observations", "structure", "combined")


def matrix(examples):
    if not examples:
        raise ValueError("no informative synthetic choices")
    base, x, correct = zip(*examples)
    lengths = np.array(list(map(len, correct)))
    start = np.r_[0, lengths.cumsum()[:-1]]
    y = np.concatenate(correct).astype(bool)
    n = np.add.reduceat(y.astype(int), start)
    if (n == 0).any() or (n == lengths).any():
        raise ValueError("each training example requires positive and negative choices")
    f = np.concatenate(x)
    offset = np.concatenate(base)
    if f.shape != (len(y), len(FEATURES)) or offset.shape != (len(y),):
        raise ValueError("invalid feature shapes")
    if not np.isfinite(f).all() or not np.isfinite(offset).all():
        raise ValueError("non-finite scores")
    return offset, f, y, start, np.repeat(np.arange(len(start)), lengths)


def objective(theta, base, x, y, start, groups):
    # The positive marginal may contain many different database records.
    unit = np.tanh((x @ theta) / 3.0)
    logits = base + 3.0 * unit

    def marginal(v):
        peak = np.maximum.reduceat(v, start)
        z = np.exp(v - peak[groups])
        normalizer = np.add.reduceat(z, start)
        return (np.log(normalizer) + peak).sum(), z / normalizer[groups]

    total, p = marginal(logits)
    hit, target = marginal(np.where(y, logits, -np.inf))
    cost = total - hit + 0.5 * RIDGE * (theta @ theta)
    grad = x.T @ ((p - target) * (1.0 - unit**2)) + RIDGE * theta
    return float(cost), grad


def learn(examples):
    base, x, y, start, groups = matrix(examples)
    out = {}
    for name in ARMS:
        data = x.copy()
        if name == "observations":
            data[:, : len(STRUCTURE)] = 0.0
        if name == "structure":
            data[:, len(STRUCTURE) :] = 0.0
        fit = minimize(
            objective,
            np.zeros(len(FEATURES)),
            jac=True,
            args=(base, data, y, start, groups),
            method="L-BFGS-B",
            options={"ftol": 1.0e-12, "maxiter": 250},
        )
        if not fit.success:
            raise RuntimeError(fit.message)
        out[name] = fit.x.tolist()
    return out


def fit(path, target, dest):
    from pxrd.expand import audit
    from pxrd.refit.evaluate import equivalent

    raw = target.read_bytes()
    if hashlib.sha256(raw).hexdigest() != TRAINING_DIGEST:
        raise ValueError("expected only the frozen remixed training manifest")
    truth = json.loads(raw)
    ids = [f"train-{i:05d}" for i in range(len(truth))]
    design = records(path, ids)
    stats = Counter()
    examples = []
    audit.setup()
    for case, rows in zip(ids, truth):
        rec = design[case]
        groups = rec["groups"]
        if len(groups) == 1:
            stats["fixed"] += 1
            continue
        match = equivalent(rows)
        y = [match(tuple(g)) for g in groups]
        if not any(y):
            stats["no_match"] += 1
        elif all(y):
            stats["all_match"] += 1
        else:
            stats["informative"] += 1
            stats["options"] += len(groups)
            stats["positive"] += sum(y)
            examples.append((rec["base"], rec["x"], y))
    result = {
        "features": FEATURES,
        "summary": stats,
        "training_sha256": TRAINING_DIGEST,
        "feature_sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "coefficients": learn(examples),
    }
    blob = json.dumps(result, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
    with dest.open("xb") as out:
        out.write(blob)
    print(dict(stats), hashlib.sha256(blob).hexdigest())


def predict(path, model, dest, combined_only=False):
    info = json.loads(model.read_bytes())
    if tuple(info["features"]) != FEATURES or info["training_sha256"] != TRAINING_DIGEST:
        raise ValueError("unexpected feature definitions or training split")
    methods = ("combined",) if combined_only else ARMS
    params = {name: np.asarray(info["coefficients"][name]) for name in methods}
    rows = records(path)
    stats = Counter()
    with dest.open("x") as out:
        for sid, item in rows.items():
            choices = {name: item[name] for name in ("original", "f", "balanced")}
            if select(item) != choices["balanced"]:
                raise ValueError("baseline score has changed")
            for name, beta in params.items():
                choices[name] = select(item, beta)
                stats[name] += int(choices[name] != choices["balanced"])
            if len({len(x) for x in choices.values()}) != 1:
                raise ValueError("changing phase count is forbidden")
            print(json.dumps([sid, choices], separators=(",", ":")), file=out)
    print(len(rows), dict(stats), hashlib.sha256(dest.read_bytes()).hexdigest())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--combined-only", action="store_true")
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--train", type=Path)
    mode.add_argument("--model", type=Path)
    args = parser.parse_args()
    if args.train:
        fit(args.data, args.train, args.output)
    else:
        predict(args.data, args.model, args.output, args.combined_only)
