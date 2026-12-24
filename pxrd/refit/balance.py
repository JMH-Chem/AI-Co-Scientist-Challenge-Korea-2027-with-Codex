"""Compare near-tied fits using anonymous public frequencies and structure matches.

Use only input profiles and the F shortlist. The phase count is fixed. No
index of previously solved structures, challenge labels or synthetic sample
membership enters the decision.
"""

import argparse
import json
import math
from collections import Counter
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
from time import monotonic

import numpy as np
from scipy.special import logsumexp

from pxrd.refit import run
from pxrd.refit.contrast import fixed_ranking
from pxrd.refit.evidence import Compatible
from pxrd.refit.flexible import Flexible, Response
from pxrd.refit.frequency import distribution, type_key
from pxrd.refit.quantize import revise
from pxrd.refit.select import read

# Natural-log scale. 80 / 100,000 is a soft transition, not a hard cap.
KNEE = 80.0
WEIGHTS = dict(raw=0.0, mild=0.5, full=1.0)
ARMS = tuple(
    f"{loss}_{weight}{pooling}"
    for loss in ("wls", "blend")
    for weight in WEIGHTS
    for pooling in ("", "_pool")
)


def penalty(rows, frequency):
    return sum(math.log1p(frequency(row) / KNEE) for row in rows)


def neighborhood(groups, match):
    """Score the mass compatible with an actual candidate, without chaining."""
    peers = [[i] for i in range(len(groups))]
    for j, first in enumerate(groups):
        for k in range(j):
            if match(first, groups[k]):
                peers[k].append(j)
                peers[j].append(k)
    return peers


def decide(scores, match, frequency):
    """Use two noise models and identical, label-free priors for both."""
    if not scores:
        raise ValueError("no valid scores")
    candidates = sorted(scores)
    costs = np.asarray([scores[r] for r in candidates], float)
    if costs.shape != (len(scores), 2) or not np.isfinite(costs).all():
        raise ValueError("expected two finite costs per mixture")
    costs -= costs.min(axis=0)
    pairs = np.column_stack((costs[:, 0], costs.mean(axis=1)))
    keep = np.flatnonzero(pairs.min(axis=1) <= 20.0)
    groups = [candidates[i] for i in keep]
    if len(groups) == 1:
        return dict.fromkeys(ARMS, groups[0]), 1
    peers = neighborhood(groups, match)
    adjustment = np.array([penalty(group, frequency) for group in groups])
    answers = {}
    for loss, errors in zip(("wls", "blend"), pairs[keep].T):
        for label, weight in WEIGHTS.items():
            key = f"{loss}_{label}"
            utility = -errors - weight * adjustment
            mass = [float(logsumexp(utility[j])) for j in peers]
            indices = range(len(groups))
            peak = int(utility.argmax())
            pool = min(indices, key=lambda i: (-mass[i], -utility[i], groups[i]))
            answers[key] = groups[peak]
            answers[key + "_pool"] = groups[pool]
    return answers, len(groups)


def rank(y, log, selection, db, match, frequency):
    previous = tuple(selection["contrast_wls"])
    out = dict.fromkeys(ARMS, previous)
    layer = len(previous) - 1
    if not 0 <= layer <= 3 or len(set(previous)) != len(previous):
        raise ValueError("invalid previous choice")
    if "contrast" not in log or log["levels"][layer]["missing"]:
        return out, 0
    if log["contrast"]["depth"] != layer + 1:
        raise ValueError("wrong depth")
    groups = {tuple(r) for r in log["shortlist"][layer]}
    if previous not in groups:
        raise ValueError("previous selection absent")

    def symbols(group):
        return frozenset().union(*(match.formula(r) for r in group))

    full = symbols(previous)
    choices = sorted(group for group in groups if symbols(group) == full)
    if len(choices) < 2:
        return out, 0
    scan = Flexible(y, db)
    scan.counts = revise(y, scan.counts)
    shape = Response(**log["contrast"]["shape"])
    selected = fixed_ranking(scan, choices, shape)[:24]
    scores = {}
    for group in sorted(set(selected) | {previous}):
        trial = scan.fit(group, shape)
        if trial.active:
            cost = (scan.energy - scan.linear(group, shape)) * scan.counts
            scores[group] = (0.5 * cost, 0.5 * trial.dev)
    if previous not in scores:
        return out, 0
    return decide(scores, match, frequency)


def start():
    global compatible, freq
    run.startup()
    compatible = Compatible(run.db)
    freq = lru_cache(maxsize=16384)(lambda r: counts.get(type_key(run.db, r), 0))


def task(i):
    sid = ids[i]
    selection = picks[sid]
    new, n = rank(profiles[i], records[sid], selection, run.db, compatible, freq)
    return sid, dict(f=selection["contrast_wls"], **new), n


def retain(decisions, earlier, arm):
    if arm is None:
        return decisions
    if arm not in ARMS or decisions["f"] != earlier["contrast_wls"]:
        raise ValueError("unmatched earlier prediction or invalid method")
    if len(decisions[arm]) != len(earlier["original"]):
        raise ValueError("the number of phases is fixed")
    return dict(original=earlier["original"], f=decisions["f"], balanced=decisions[arm])


def main(args):
    global counts, ids, profiles, records, picks
    ids, _, profiles = run.read(args.inputs)
    records, picks = map(read, (args.fits, args.choices))
    if records.keys() != set(ids) or picks.keys() != set(ids):
        raise ValueError("unmatched observations")
    counts = distribution(args.frequency)
    start_time = monotonic()
    stats = Counter()
    with args.output.open("x") as f, Pool(args.workers, initializer=start) as pool:
        for j, (sid, decisions, n) in enumerate(pool.imap(task, range(len(ids))), 1):
            outcome = retain(decisions, picks[sid], args.keep)
            f.write(json.dumps([sid, outcome], allow_nan=False, separators=(",", ":")) + "\n")
            stats.update(examined=int(n > 0), close=int(n > 1), options=n)
            for arm in ARMS:
                if tuple(decisions["f"]) != decisions[arm]:
                    stats[arm] += 1
            if j in (1, 10, len(ids)) or j % 100 == 0:
                f.flush()
                print(j, dict(stats), round(monotonic() - start_time, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("choices", type=Path)
    p.add_argument("frequency", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--keep", choices=ARMS, help="export only one registered ranker")
    main(p.parse_args())
