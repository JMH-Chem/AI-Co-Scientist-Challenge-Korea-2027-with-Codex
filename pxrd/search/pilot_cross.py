"""Cross two frozen pilot training matrices with two Linux inference environments.

This never reads real diffraction data. The label is a stick-template ID set
conditional on the synthetic depth. No result is eligible for a submission.
"""

import argparse
import hashlib
import json
import os
import platform
from collections import Counter
from importlib.metadata import version
from pathlib import Path
from time import monotonic

import numpy as np

from pxrd.search import pilot
from pxrd.search.ranking import Collect, Policy, merge

ENV = {
    "current": ("2.5.5", "1.18.1", "1.10.0"),
    "prior": ("1.26.4", "1.14.1", "1.6.0"),
}
TRAIN = 480
TEST = 240
FIELDS = ("features", "labels", "sizes", "paths")
LIMITS = (40, 80)


def environment():
    versions = tuple(version(lib) for lib in ("numpy", "scipy", "scikit-learn"))
    threads = ("OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "OMP_NUM_THREADS")
    if (
        platform.python_version() != "3.12.14"
        or platform.machine() != "x86_64"
        or platform.system() != "Linux"
        or version("lightgbm") != "4.6.0"
        or any(os.getenv(name) != "1" for name in threads)
    ):
        raise ValueError("use the registered single-threaded Linux runtime")
    for name, accepted in ENV.items():
        if versions == accepted:
            return name
    raise ValueError("unregistered numerical dependencies")


def fingerprint(data):
    return hashlib.sha256(data).hexdigest()


def write(path, obj):
    with path.open("x") as out:
        print(json.dumps(obj, sort_keys=True, allow_nan=False, indent=2), file=out)
    print(path.name, fingerprint(path.read_bytes()), flush=True)


def collect(i):
    inputs, truth, scans = pilot.case(2027, 0, i)
    log = Collect()
    pilot.search(scans[i % 3], *inputs, project=pilot.numpy_project, width=32, policy=log)
    labelled = log.labelled(truth.issuperset)
    for (x, y), (_, rows) in zip(labelled, log.groups, strict=True):
        yield x, y, [list(row) + [-1] * (4 - len(row)) for row in rows]


def matrix(folder, name):
    with np.load(folder / (name + ".npz"), allow_pickle=False) as data:
        if tuple(data.files) != FIELDS:
            raise ValueError("unexpected matrix metadata")
        x, y, sizes, rows = (data[key] for key in FIELDS)
    if (
        x.shape != (50693, 17)
        or x.dtype != np.float32
        or not np.isfinite(x).all()
        or y.shape != (len(x),)
        or not np.isin(y, (0, 1)).all()
        or y.sum() != 668
        or sizes.shape != (1440,)
        or not np.all(sizes > 0)
        or sizes.sum() != len(x)
        or rows.shape != (len(x), 4)
        or not np.all((-1 <= rows) & (rows < 144))
    ):
        raise ValueError("unexpected pilot training matrix")
    return x, y, sizes, rows


def train(folder, name):
    t = monotonic()
    entries = []
    for i in range(TRAIN):
        entries.extend(collect(i))
        if (i + 1) % 60 == 0:
            print(i + 1, "training observations", round(monotonic() - t, 1), flush=True)
    x, y, rows = zip(*entries, strict=True)
    with (folder / (name + ".npz")).open("xb") as out:
        np.savez(
            out,
            features=np.concatenate(x),
            labels=np.concatenate(y),
            sizes=np.array(list(map(len, y)), "<i4"),
            paths=np.concatenate(rows).astype("<i4"),
        )
    matrix(folder, name)


def model(values):
    x, y, sizes, _ = values
    boundaries = np.cumsum(sizes)[:-1]
    groups = list(zip(np.split(x, boundaries), np.split(y, boundaries), strict=True))
    result = Policy(groups, method="rank", seed=2027)
    if result.mixed != 545:
        raise ValueError("different number of informative groups")
    return result


def pins(folder):
    tables, policies = {}, {}
    for name in ENV:
        table = matrix(folder, name)
        estimator = model(table)
        tables[name] = {
            field: fingerprint(v.tobytes()) for field, v in zip(FIELDS, table, strict=True)
        }
        tables[name]["booster"] = fingerprint(estimator.model.booster_.model_to_string().encode())
        policies[name] = estimator
    return tables, policies


def verify(folder):
    current, models = pins(folder)
    for name in ENV:
        if current != json.loads((folder / f"{name}-fit.json").read_bytes()):
            raise ValueError("training matrices or boosters differ on identical inputs")
    return models


def evaluation(folder):
    models = verify(folder)
    start = monotonic()
    outcomes = []
    for i in range(TEST):
        inputs, truth, scans = pilot.case(2029, 1, i)
        for y in scans:
            _, _, common = pilot.trace_search(y, inputs, 16)
            row = dict(signal=fingerprint(y.tobytes()), truth=sorted(map(int, truth)))
            for name, policy in models.items():
                _, _, ranked = pilot.trace_search(y, inputs, 32, policy)
                for limit in LIMITS:
                    depths = merge(common, ranked, limit=limit)
                    options = depths[len(truth) - 1] if len(depths) >= len(truth) else []
                    retained = any(truth == frozenset(q.rows) for q in options)
                    winner = pilot.choose(y, options, inputs[3])[0] if options else None
                    row[f"{name}{limit}"] = dict(
                        retained=retained,
                        exact=bool(winner is not None and truth == frozenset(winner.rows)),
                        selected=sorted(map(int, winner.rows)) if winner is not None else [],
                    )
            outcomes.append(row)
        if (i + 1) % 20 == 0:
            print(i + 1, "evaluation triplets", round(monotonic() - start, 1), flush=True)
    return outcomes


def differences(first, second):
    if len(first) != len(second):
        raise ValueError("unmatched observations")
    counts = Counter()
    for a, b in zip(first, second, strict=True):
        counts["selected"] += int(a["selected"] != b["selected"])
        counts["retained"] += int(a["retained"] != b["retained"])
        counts["gain"] += int(b["exact"] and not a["exact"])
        counts["loss"] += int(a["exact"] and not b["exact"])
    return dict(counts)


def aligned(first, second):
    """Compare common features by group and path, without changing training order."""

    def positions(values):
        _, _, sizes, paths = values
        group = np.repeat(np.arange(len(sizes)), sizes)
        keys = np.column_stack([group, paths])
        mapping = {tuple(row): i for i, row in enumerate(keys)}
        if len(mapping) != len(paths):
            raise ValueError("duplicate path in a training group")
        return mapping

    a, b = positions(first), positions(second)
    common = sorted(a.keys() & b.keys())
    if not common:
        raise ValueError("no shared training candidates")
    left, right = np.array([a[k] for k in common]), np.array([b[k] for k in common])
    delta = np.abs(first[0][left].astype(float) - second[0][right])
    return dict(
        matched=len(common),
        shifted=int((left != right).sum()),
        shifted_groups=len({k[0] for k in common if a[k] != b[k]}),
        changed_labels=int((first[1][left] != second[1][right]).sum()),
        different_rows=int(delta.any(axis=1).sum()),
        different_cells=int(np.count_nonzero(delta)),
        by_column=np.count_nonzero(delta, axis=0).tolist(),
        maxima=delta.max(axis=0).tolist(),
    )


def report(folder):
    verify(folder)
    a, b = (matrix(folder, n) for n in ENV)
    fitted = [json.loads((folder / f"{n}-evaluation.json").read_bytes()) for n in ENV]
    if any(len(v) != TEST * len(pilot.HEIGHTS) for v in fitted):
        raise ValueError("incomplete synthetic evaluation")
    if any(u["truth"] != v["truth"] for u, v in zip(*fitted, strict=True)):
        raise ValueError("changed synthetic targets")
    changes = sum(u["signal"] != v["signal"] for u, v in zip(*fitted, strict=True))
    same = {key: bool(np.array_equal(u, v)) for key, u, v in zip(FIELDS, a, b, strict=True)}
    result = dict(training_equal=same, different_signals=changes)
    result["aligned"] = aligned(a, b)
    for limit in LIMITS:
        rows = {
            f"{fit}_{test}": [v[f"{fit}{limit}"] for v in data]
            for test, data in zip(ENV, fitted, strict=True)
            for fit in ENV
        }
        metrics = {
            title: [sum(int(v[q]) for v in values) for q in ("retained", "exact")]
            for title, values in rows.items()
        }
        pairs = {}
        for name in ENV:
            pairs["fixed_fit_" + name] = differences(rows[name + "_current"], rows[name + "_prior"])
            pairs["fixed_eval_" + name] = differences(
                rows["current_" + name], rows["prior_" + name]
            )
        pairs["both"] = differences(rows["current_current"], rows["prior_prior"])
        result[f"D{limit}"] = dict(scores=metrics, comparisons=pairs)
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("step", choices=("train", "fit", "evaluate", "report"))
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    name = environment()
    if args.step == "train":
        train(args.folder, name)
    elif args.step == "fit":
        write(args.folder / (name + "-fit.json"), pins(args.folder)[0])
    elif args.step == "evaluate":
        write(args.folder / (name + "-evaluation.json"), evaluation(args.folder))
    else:
        write(args.folder / "report.json", report(args.folder))
