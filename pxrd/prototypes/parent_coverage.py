"""Aggregate reachability in the fixed one-hidden synthetic tuning split only."""

import hashlib
import json
from collections import Counter
from contextlib import closing
from functools import lru_cache
from pathlib import Path

import numpy as np

from pxrd.library import SYMBOL, connect
from pxrd.prototypes.co_phases import witnesses
from pxrd.prototypes.complete import choose, jobs, worthwhile
from pxrd.refit.evaluate import records
from pxrd.refit.withhold import omit

FROZEN = {
    "split/tune.json": "273dfb749ca70c263a03a2d1d247ff8adb86936317898e98b76ecad3d7e3a80d",
    "tune-metric-miss.jsonl": "c89edaff51cf87971c579024cbc8d9ca1a4d81ebaa5e44a814412571f044f9c2",
    "window-tune-miss/final.jsonl": "a39e8dd3e584991104c1c0263e85eb6e99c816894daaf8528cfbbcddb62871c8",
}


def inspect(target, hidden, log, window, elements):
    selected = window["original"]
    level = log["levels"][len(selected) - 1]
    if (
        level["rows"] != selected
        or hidden not in target
        or hidden in selected
        or any(hidden in group for layer in log["shortlist"] for group in layer)
    ):
        raise ValueError("expected the verified one-hidden selection")
    if choose(window, 0.60) or not worthwhile(level):
        return Counter()
    if len(target) == 1:
        return Counter(eligible=1, single=1)
    stats = Counter(eligible=1, mixture=1)
    fixed = frozenset(target) - {hidden}
    unknown = frozenset(elements(hidden))
    universe = frozenset().union(*(elements(r) for r in target))
    present = {r: elements(r) for r in selected}
    options = {(frozenset(p), s) for p, s in jobs(level, present, universe)}
    if (fixed, unknown) in options:
        stats["original"] = 1
        return stats
    stats.update(
        unreachable=1,
        changed_depth=int(len(selected) != len(target)),
        shared_only=int(fixed < set(selected) and len(unknown) <= 4),
        witnessed=int(any(fixed <= set(g) and len(g) - len(fixed) <= 1 for g in witnesses(log))),
        anywhere=int(any(fixed <= set(g) for layer in log["shortlist"] for g in layer)),
    )
    return stats


def main():
    for name, digest in FROZEN.items():
        with Path(name).open("rb") as f:
            if hashlib.file_digest(f, "sha256").hexdigest() != digest:
                raise ValueError("unexpected synthetic tuning files")
    truth, fits, predictions = map(Path, FROZEN)
    targets = json.loads(truth.read_bytes())
    names = [f"tune-{i:05}" for i in range(len(targets))]
    logs, selected = records(fits, names), records(predictions, names)
    totals = Counter()
    with closing(connect()) as db:

        @lru_cache(maxsize=None)
        def elements(row):
            data = db.execute("select numbers from systems where id=?", (row + 1,)).fetchone()
            return frozenset(SYMBOL[i] for i in np.frombuffer(data[0], "<i4"))

        for key, target, hidden in zip(names, targets, omit(targets), strict=True):
            totals.update(inspect(target, hidden, logs[key], selected[key], elements))
    print(json.dumps(totals, sort_keys=True))


if __name__ == "__main__":
    main()
