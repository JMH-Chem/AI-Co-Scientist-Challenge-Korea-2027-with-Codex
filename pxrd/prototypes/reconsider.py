"""Recheck an inadequate generated WINDOW phase against independent raw proposals.

Use the frozen PROTECTED decisions for all additions. A replacement must
explain a previously poor fit and beat both the public and generated model,
including the evidence outside the most favorable two degrees in each case.
"""

import argparse
import json
import math
import time
from collections import Counter
from pathlib import Path

from pxrd.prototypes import adequacy, confirm, window
from pxrd.prototypes.freeze import merge
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit import run
from pxrd.refit.flexible import prior
from pxrd.refit.select import read


def inadequate(record):
    """Reject well explained scans before attempting alternate hypotheses."""
    model = record["model"]
    if model is None:
        return False
    measured = (record.get("confirmation") or {}).get("new", model["dev"])
    cost = model.get("penalty", 0.0)
    if min(measured, cost) < 0 or not math.isfinite(measured + cost):
        raise ValueError("invalid deviance or parameter penalty")
    return measured + cost > adequacy.LIMIT


def reconsider(y, db, log, baseline, protected, trials):
    validate_decisions(log, baseline, protected)
    merge([baseline, *trials])
    if not inadequate(baseline):
        return protected, Counter(preserved=1)
    stats = Counter(flagged=1)
    original = baseline["model"]
    scan = confirm.setup(y, db)
    before = confirm.indexed(scan, original)
    if not before.active or before.dev + prior(before.shape) <= adequacy.LIMIT:
        return protected, stats
    stats["reopened"] = 1
    public = dict(baseline, model=None)
    public.pop("confirmation", None)
    level = log["levels"][len(public["original"]) - 1]
    new, checks = window.propose(y, db, level, public, trials, protect_window=True)
    stats.update(checks)
    label, candidate = adequacy.decision(log, public, new)
    if label != "added":
        return protected, stats
    stats["adequate"] = 1
    # Refitting the previous model with no internal-coordinate penalty
    # makes the second test conservative. The new model pays its full cost.
    comparison = window.evidence(scan, confirm.setup(y, db), before, candidate["model"])
    if comparison is None:
        return protected, stats
    stats["replaced"] = 1
    return dict(candidate, replacement=comparison), stats


def main(args):
    ids, _, data = run.read(args.inputs)
    logs = read(args.log)
    frozen = read(args.window)
    protected = read(args.protected)
    branches = [read(path) for path in args.raw]
    if not ids or any(rows.keys() != set(ids) for rows in (logs, frozen, protected, *branches)):
        raise ValueError("unmatched observations")
    run.startup()
    start = time.monotonic()
    counts = Counter()
    with args.output.open("x") as out:
        for j, (sid, y) in enumerate(zip(ids, data, strict=True), 1):
            record, stats = reconsider(
                y, run.db, logs[sid], frozen[sid], protected[sid], [b[sid] for b in branches]
            )
            print(json.dumps([sid, record], allow_nan=False, separators=(",", ":")), file=out)
            counts.update(stats)
            if j in (1, 10, len(ids)) or j % 200 == 0:
                out.flush()
                print(j, dict(counts), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs", "log", "window", "protected", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("raw", type=Path, nargs=11)
    main(p.parse_args())
