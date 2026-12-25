"""Verify a relaxed candidate using diffraction evidence outside its best interval.

Start from the frozen substitution model. Preserve every strict acceptance,
including its CIF. A rejected model is not a proposal at the lower threshold.
The resulting file uses fraction=0.60 (0.25 only in the subsequent SPREAD arm).
"""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np

from pxrd.prototypes.complete import choose
from pxrd.prototypes.confirm import incumbent, indexed, setup, uncertainty
from pxrd.prototypes.freeze import merge
from pxrd.prototypes.relax import improve
from pxrd.refit import run
from pxrd.refit.flexible import prior
from pxrd.refit.select import read
from pxrd.refit.spectral import Spectrum

FRACTION = 0.60
SPREAD = 0.25
BINS = 201  # Include both endpoints of a two-degree interval at 0.01 degrees.


def outside(contributions, length=BINS, *, pair=False):
    """Minimum evidence remaining when a contiguous run of bins is omitted."""
    x = np.asarray(contributions, dtype=float)
    if x.ndim != 1 or not 0 < length < len(x) or not np.isfinite(x).all():
        raise ValueError("invalid working evidence or window size")
    prefix = np.empty(len(x) + 1)
    prefix[0] = 0
    np.cumsum(x, out=prefix[1:])
    total = prefix[-1]
    sums = prefix[length:] - prefix[:-length]
    maximum = np.max(sums)
    if pair:
        if 2 * length > len(x):
            raise ValueError("two non-overlapping windows do not fit")
        # For each start of the second interval the prefix maximum yields
        # the best disjoint first one. Removing 0 or 1 is also permitted.
        both = np.maximum.accumulate(sums)[:-length] + sums[length:]
        maximum = max(0.0, maximum, np.max(both))
    return float(total), float(total - maximum)


def strong(old, new, cost=0.0, *, spread=False):
    if not np.isfinite([old, new, cost]).all() or min(old, new, cost) < 0:
        raise ValueError("invalid deviance or internal parameter cost")
    return old - new - cost > max(120.0, (SPREAD if spread else FRACTION) * (old - 8501))


def evidence(a, b, previous, model, *, spread=False):
    """Use shared variance when comparing peaks of very different intensities."""
    new = indexed(b, model)
    if not new.active:
        return None
    cost = float(model.get("penalty", 0))
    start = previous.dev + prior(previous.shape)
    end = new.dev + prior(new.shape)
    if not strong(start, end, cost, spread=spread):
        return None
    x, y = previous.mean, new.mean
    var = np.maximum((x + y) / 2, 0.3 / a.counts) / a.counts
    var += (uncertainty(a, previous) + uncertainty(b, new)) / 2
    total, rest = outside(((a.y - x) ** 2 - (a.y - y) ** 2) / var, pair=spread)
    if total - cost <= 120 or rest - cost <= 40:
        return None
    return dict(old=float(start), new=float(end), penalty=cost, stressed=total, outside=rest)


def propose(y, db, level, base, challengers, *, spread=False, protect_window=False):
    merge([base, *challengers])
    if level["rows"] != base["original"] or level["dev"] != base["dev"]:
        raise ValueError("inconsistent fitted observation")
    stats = Counter()
    if choose(base, FRACTION if (spread or protect_window) else 0.90):
        return base, Counter(preserved=1)
    # In particular, do not activate earlier unapproved models by changing
    # the fraction at export. All new models must pass the tests above.
    result = dict(base, model=None)
    result.pop("confirmation", None)
    options = []
    scan = None
    for trial in challengers:
        if not choose(trial, 0.20):
            continue
        model = trial["model"]
        stats["screened"] += 1
        if strong(level["dev"], model["dev"], model.get("penalty", 0), spread=spread):
            options.append(model)
        if scan is None:
            scan = Spectrum(y, db)
        refined = improve(scan, model)
        if refined and strong(level["dev"], refined["dev"], refined["penalty"], spread=spread):
            options.append(refined)
    if not options:
        return result, stats
    a = setup(y, db)
    old = incumbent(a, level)
    approved = []
    for trial in options:
        stats["checked"] += 1
        data = evidence(a, setup(y, db), old, trial, spread=spread)
        if data:
            approved.append((trial, data))
    if approved:
        model, report = min(approved, key=lambda pair: pair[1]["new"] + pair[1]["penalty"])
        result.update(model=model, confirmation=report)
        stats["accepted"] += 1
    return result, stats


def main(args):
    ids, _, y = run.read(args.inputs)
    primary = read(args.primary)
    logs = read(args.fits)
    branches = list(map(read, args.challengers))
    keys = set(ids)
    if len(ids) != len(keys) or any(a.keys() != keys for a in [logs, primary, *branches]):
        raise ValueError("unmatched observations")
    run.startup()
    counts = Counter()
    with args.output.open("x") as out:
        for i, sid in enumerate(ids):
            first = primary[sid]
            level = logs[sid]["levels"][len(first["original"]) - 1]
            record, stats = propose(
                y[i],
                run.db,
                level,
                first,
                [b[sid] for b in branches],
                spread=args.spread,
                protect_window=args.protect_window,
            )
            counts.update(stats)
            print(json.dumps([sid, record], separators=(",", ":"), allow_nan=False), file=out)
            if (i + 1) % 200 == 0 or i + 1 == len(ids):
                print(i + 1, dict(counts), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("primary", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("challengers", type=Path, nargs="+")
    rule = p.add_mutually_exclusive_group()
    rule.add_argument("--protect-window", action="store_true", help="preserve WINDOW at 60%")
    rule.add_argument(
        "--spread", action="store_true", help="start from WINDOW, remove up to two disjoint bands"
    )
    main(p.parse_args())
