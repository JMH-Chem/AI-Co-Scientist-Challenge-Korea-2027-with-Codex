"""Synthetic-only scoring of a frozen add-one public decision."""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.expand import audit
from pxrd.prototypes import adequacy, window
from pxrd.prototypes.check import check
from pxrd.refit.catalogue_gap import BASE, validate
from pxrd.refit.evaluate import equivalent, records
from pxrd.refit.extra import BINS, ORIGINAL_COST, proposals, threshold, validate_decisions
from pxrd.refit.withhold import omit


def verify(evidence, count):
    """Verify logged decision bounds. Raw pointwise values stay with inference."""
    old, new = evidence["old"], evidence["new"]
    halves = evidence["interleaved"]
    total, outside = evidence["stressed"], evidence["outside"]
    cost = threshold(count)
    if (
        len(halves) != 2
        or not np.isfinite([old, new, total, outside, *halves]).all()
        or min(old, new) < 0
        or evidence["threshold"] != cost
        or new > adequacy.LIMIT
        or old - new <= max(cost, window.FRACTION * (old - BINS))
        or min(halves) <= 0
        or not np.isclose(sum(halves), total, rtol=1e-9)
        or total <= cost
        or outside <= ORIGINAL_COST
    ):
        raise ValueError("invalid add-one evidence")


def accepted(log, old, trial, hidden=None, limited=False):
    validate_decisions(log, old)
    if trial is None:
        return None
    level = log["levels"][len(old["original"]) - 1]
    rows = tuple(trial["rows"])
    if (
        not level["active"]
        or level["missing"]
        or rows not in proposals(log, old["original"])
        or hidden in rows
        or (limited and any(i >= BASE for i in rows))
    ):
        raise ValueError("ineligible or withheld row in addition")
    verify(trial["public"], log["candidates"])
    if (trial["generated"] is None) != (old["model"] is None):
        raise ValueError("missing or extraneous second comparison")
    if trial["generated"] is not None:
        verify(trial["generated"], log["candidates"])
        if trial["generated"]["new"] != trial["public"]["new"]:
            raise ValueError("inconsistent final public fit")
    return rows


def score(task):
    target, old, trial, hidden, limited, log = task
    k, before = check((target, old, hidden, limited, log, False))
    previous = bool(before["loose_ok"])
    rows = accepted(log, old, trial, hidden, limited)
    current = bool(equivalent(target)(rows)) if rows else previous
    return k, Counter(
        n=1,
        previous_ok=int(previous),
        pooled_ok=int(current),
        changed=int(rows is not None),
        replaced_generated=int(rows is not None and old["model"] is not None),
        gain=int(current and not previous),
        loss=int(previous and not current),
    )


def main(args):
    split = args.manifest.stem
    if split not in {"tune", "test"}:
        raise ValueError("synthetic evaluation only")
    truth = json.loads(args.manifest.read_text())
    ids = [f"{split}-{i:05}" for i in range(len(truth))]
    old, trials, logs = (records(p, ids) for p in (args.previous, args.trial, args.fits))
    limited = args.shift == "source"
    if limited:
        validate(truth, BASE)
        hidden = list(map(max, truth))
    elif args.shift == "single":
        hidden = omit(truth)
    else:
        hidden = [None] * len(truth)
    tasks = (
        (target, old[s], trials[s], h, limited, logs[s])
        for target, s, h in zip(truth, ids, hidden, strict=True)
    )
    tally = {str(k): Counter() for k in (1, 2, 3, 4, "all")}
    with Pool(args.workers, initializer=audit.setup) as pool:
        for k, counts in pool.imap_unordered(score, tasks, chunksize=8):
            tally[str(k)].update(counts)
            tally["all"].update(counts)
    n = tally["all"]
    if n["pooled_ok"] - n["previous_ok"] != n["gain"] - n["loss"]:
        raise ValueError("inconsistent paired counts")
    print(json.dumps(tally, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "previous", "trial", "fits"):
        p.add_argument(name, type=Path)
    p.add_argument("--shift", choices=("none", "single", "source"), required=True)
    p.add_argument("--workers", type=int, default=1)
    main(p.parse_args())
