"""Attribute changes from generated CIFs to the failure stages of a public search.

Run only after scoring both frozen submissions. Recompute the diagnosis for
samples whose output contains a generated structure, then adjust the aggregate
public audit. Nothing about individual samples is written out.
"""

import argparse
import json
from collections import Counter
from pathlib import Path

from pxrd.expand import audit
from pxrd.prototypes.report import validate
from pxrd.refit.audit import compare
from pxrd.refit.select import read as records
from pxrd.report import read
from pxrd.search.retry import keys

CATEGORIES = ("absent", "lost", "count", "rank", "correct")


def stage(row):
    flags = [
        key for key in CATEGORIES if row[key if key in ("absent", "lost") else "before_" + key]
    ]
    if len(flags) != 1:
        raise ValueError("public diagnoses must form a partition")
    return flags[0]


def transition(stats, previous, success):
    stats["indexed"] += 1
    if previous == "correct":
        if not success:
            stats["replacement_loss"] += 1
            stats["correct"] -= 1
        return
    if success:
        stats["rescued_" + previous] += 1
        stats[previous] -= 1
        stats["correct"] += 1


def report(args):
    audit.ROOT = args.reference
    audit.setup()
    truth = read(args.reference / "target.json")
    counts = {s: len(v) for s, v in truth.items()}
    data = records(args.fits)
    if data.keys() != truth.keys():
        raise ValueError("incomplete search")
    public = read(args.audit)
    submitted = {}
    scores = {}
    for arm in (args.before, args.after):
        submitted[arm] = read(Path("runs") / arm / "predictions.json")
        info = read(Path(arm + "-results.json"))
        validate(counts, submitted[arm], info)
        scores[arm] = info["samples"]
    stats = {}
    for k, a in public.items():
        stats[k] = Counter(
            {
                key: a[key if key in ("absent", "lost") else args.before + "_" + key]
                for key in CATEGORIES
            }
        )
        stats[k]["replacement_loss"] = 0
    for sid, paths in truth.items():
        n = counts[sid]
        old = submitted[args.before][sid]
        new = submitted[args.after][sid]
        if not any(Path(v).name.startswith("indexed_") for v in new):
            if old != new or scores[args.before][sid] != scores[args.after][sid]:
                raise ValueError("unexpected change outside indexed predictions")
            continue
        keep = data[sid]["shortlist"]
        row = compare(
            paths,
            dict(before=keys(old)),
            keep[n - 1] if n <= len(keep) else [],
            dict(before=scores[args.before][sid]),
            {},
        )
        for group in (str(n), "all"):
            transition(stats[group], stage(row), scores[args.after][sid])
    for k, s in stats.items():
        group = [sid for sid, n in counts.items() if k == "all" or str(n) == k]
        actual = sum(scores[args.after][sid] for sid in group)
        if (
            min(s.values()) < 0
            or s["correct"] != actual
            or sum(s[j] for j in CATEGORIES) + s["replacement_loss"] != len(group)
        ):
            raise ValueError("public audit and final outcomes do not reconcile")
    return stats


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("audit", type=Path)
    p.add_argument("before")
    p.add_argument("after")
    print(json.dumps(report(p.parse_args()), indent=2))
