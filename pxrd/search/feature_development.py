"""Freeze the original two feature ablations with A's automatic phase count.

No previous retry lists, validation structures or grades are available here.
The separate registration step verifies B40 and D40 against their originals.
"""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
from scipy.ndimage import gaussian_filter1d

from pxrd.common import read_inputs
from pxrd.expand.sparse import load
from pxrd.search import paired, ranking
from pxrd.search.physics import choose
from pxrd.search.retry import keys, should_retry, training_groups
from pxrd.search.stages import beams, submit

MODELS = {
    "C0": ("extra", False),
    "C40": ("extra", True),
    "D0": ("rank", False),
    "D40": ("rank", True),
}
ARMS = ("B40", *MODELS)
NEW = ("D0", "C40", "C0")
CONTROLS = ("B40", "D40")
RETRIED = 675


def train(workers):
    groups = training_groups(Path("rank_train.json"), workers)
    if len(groups) != 3600:
        raise ValueError("changed training groups")
    result = {"B40": None}
    for name, (method, weak) in MODELS.items():
        policy = ranking.Policy(groups, method, weak)
        if policy.mixed != 1237 or policy.cols != (17 if weak else 12):
            raise ValueError("inconsistent feature set or training targets")
        result[name] = policy
        print("trained", name, policy.cols, len(groups), policy.mixed, flush=True)
    return result


def compare_one(y, raw, inputs, first, incumbent, policies):
    if tuple(policies) != ARMS or policies["B40"] is not None:
        raise ValueError("incomplete development controls")
    start = process_time()
    repeated, initial = paired.reserve(inputs, y, 16)
    depth = len(incumbent.rows)
    if repeated != first or incumbent not in first[depth - 1]:
        raise ValueError("A changed")
    times = {"recover_A": process_time() - start}
    chosen, rows = {}, {}
    for name, policy in policies.items():
        start = process_time()
        _, extra = paired.reserve(inputs, y, 32, policy)
        merged = ranking.merge(initial, extra, limit=40)
        times["search_" + name] = process_time() - start
        start = process_time()
        winner = choose(raw, merged[depth - 1], inputs[3])[0]
        if winner not in merged[depth - 1] or len(winner.rows) != depth:
            raise ValueError("invalid physics selection")
        times["choose_" + name] = process_time() - start
        chosen[name] = winner
        rows[name] = [[s.rows for s in level] for level in merged]
    return chosen, rows, times


def worker(i):
    sid = ids[i]
    candidates = pool[i]
    initial = keys(direct[sid])
    if not np.isin(initial, candidates).all():
        raise ValueError("pursuit uses a different bank")
    inputs = elements[i], candidates, pool.sets(i, candidates, bank), bank, initial
    return sid, compare_one(profiles[i], observed[i], inputs, original[sid], frozen[sid], policies)


def baseline(ids, original, count, physics, probs):
    frozen, retry = {}, []
    for i, sid in enumerate(ids):
        predicted = keys(count[sid])
        options = original[sid][len(predicted) - 1]
        if options[0].rows != predicted:
            raise ValueError("automatic count changed")
        chosen = [v for v in options if v.rows == keys(physics[sid])]
        if len(chosen) != 1:
            raise ValueError("A selection changed")
        frozen[sid] = chosen[0]
        if should_retry(probs[sid]):
            retry.append(i)
    return frozen, retry


def run(workers):
    global ids, elements, profiles, observed, original, pool, bank, direct, frozen, policies
    output = Path("feature-paths.jsonl")
    if workers <= 0 or output.exists() or any(Path("runs").glob("retry_*")):
        raise ValueError("positive worker count and fresh outputs required")
    ids, elements, profiles = read_inputs()
    with np.load("pxrd-challenge/inputs/profiles.npz") as z:
        observed = gaussian_filter1d(z["profiles"].astype(float), 1, axis=1)[:, ::2].copy()
    original = beams()
    probs = json.loads(Path("count_probs.json").read_bytes())
    auto, direct, physics = [
        json.loads(Path("runs", name, "predictions.json").read_bytes())
        for name in ("auto", "pursuit", "physics")
    ]
    if (
        len(ids) != 2000
        or len(set(ids)) != 2000
        or any(set(data) != set(ids) for data in (original, probs, auto, direct, physics))
    ):
        raise ValueError("inconsistent input population")
    frozen, retry = baseline(ids, original, auto, physics, probs)
    if len(retry) != RETRIED:
        raise ValueError("retry gate changed")
    start = perf_counter()
    policies = train(workers)
    print("training seconds", perf_counter() - start, flush=True)
    _, _, pool, bank = load(elements)
    selected = {arm: frozen.copy() for arm in ARMS}
    totals = Counter()
    start = perf_counter()
    with output.open("x") as out, Pool(workers) as procs:
        for j, (sid, (chosen, rows, times)) in enumerate(procs.imap(worker, retry), 1):
            for name, state in chosen.items():
                selected[name][sid] = state
            totals.update(times)
            print(json.dumps([sid, rows], separators=(",", ":")), file=out)
            if j % 50 == 0 or j in (1, 10, RETRIED):
                print("retried", j, "seconds", perf_counter() - start, flush=True)
    print("CPU seconds", json.dumps(totals), flush=True)
    for arm, predictions in selected.items():
        submit("retry_" + arm.lower(), predictions)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--workers", type=int, default=1)
    run(p.parse_args().workers)
