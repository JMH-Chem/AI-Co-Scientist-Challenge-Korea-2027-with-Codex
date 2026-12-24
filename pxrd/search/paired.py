"""Freeze six paired submissions from a single A run. Does not open references."""

import argparse
import json
import resource
from collections import Counter
from multiprocessing import Pool
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
from scipy.ndimage import gaussian_filter1d

from pxrd.common import read_inputs
from pxrd.search.beam import search
from pxrd.search.guided import guided_search
from pxrd.search.physics import choose
from pxrd.search.ranking import merge
from pxrd.search.retry import keys, should_retry, train
from pxrd.search.stages import beams, submit

ARMS = ("B40", "B80", "D40", "D80", "U80", "W80")


def reserve(inputs, y, width, policy=None):
    rows = []
    depths = search(
        y, *inputs, width=width, policy=policy, reserve=lambda d, states: rows.append(states)
    )
    return depths, rows


def compare_one(y, raw, inputs, depth, first, incumbent, meta, model):
    """Time CPU per option. Share the first pass and the 40/80 search paths."""
    start = process_time()
    repeated, initial = reserve(inputs, y, 16)
    if repeated != first:
        raise ValueError("cannot reproduce A, check DB, environment and direct paths")
    if incumbent not in first[depth - 1]:
        raise ValueError("A prediction not found at the frozen depth")
    times = {"recover_A": process_time() - start}
    layers = {}
    for label, policy in (("B", None), ("D", model)):
        start = process_time()
        _, additional = reserve(inputs, y, 32, policy)
        large = merge(initial, additional, limit=80)
        layers[label + "80"] = large
        layers[label + "40"] = [row[:40] for row in large]
        times[label] = process_time() - start
    for label in ("U80", "W80"):
        start = process_time()
        layers[label] = guided_search(
            y, raw, inputs, meta, label == "W80", layers["B80"], incumbent
        )
        times[label] = process_time() - start
    chosen, rows = {}, {}
    for name in ARMS:
        start = process_time()
        chosen[name], _ = choose(raw, layers[name][depth - 1], inputs[3])
        times["choose_" + name] = process_time() - start
        rows[name] = [[s.rows for s in level] for level in layers[name]]
    return chosen, rows, times


def worker(i):
    sid = ids[i]
    candidates = pool[i]
    initial = keys(direct[sid])
    if not np.isin(initial, candidates).all():
        raise ValueError("pursuit uses a different bank")
    inputs = elements[i], candidates, pool.sets(i, candidates, bank), bank, initial
    incumbent = frozen[sid]
    return sid, compare_one(
        profiles[i],
        observed[i],
        inputs,
        len(incumbent.rows),
        original[sid],
        incumbent,
        fits[sid],
        policy,
    )


def run(training, workers):
    from pxrd.expand.sparse import load

    global ids, elements, profiles, observed, original, pool, bank, direct, fits, frozen, policy
    destination = Path("paired.jsonl")
    if destination.exists() or any(Path("runs", "retry_" + arm.lower()).exists() for arm in ARMS):
        raise FileExistsError("use fresh paired output paths")
    start = perf_counter()
    policy = train(training, "D", workers=workers)
    print("training seconds", perf_counter() - start, flush=True)
    ids, elements, profiles = read_inputs()
    with np.load("pxrd-challenge/inputs/profiles.npz") as z:
        observed = gaussian_filter1d(z["profiles"].astype(float), 1, axis=1)[:, ::2].copy()
    original = beams()
    fits = json.loads(Path("stage_fits.json").read_text())
    probs = json.loads(Path("count_probs.json").read_text())
    auto, direct, physics = [
        json.loads(Path("runs", name, "predictions.json").read_text())
        for name in ("auto", "pursuit", "physics")
    ]
    if any(set(d) != set(ids) for d in [original, fits, probs, auto, direct, physics]):
        raise ValueError("inconsistent baseline manifests")
    frozen = {}
    for sid in ids:
        options = original[sid][len(auto[sid]) - 1]
        if options[0].rows != keys(auto[sid]):
            raise ValueError("automatic count or A shortlist changed")
        winner = keys(physics[sid])
        frozen[sid] = next(s for s in options if s.rows == winner)
    selected = {arm: frozen.copy() for arm in ARMS}
    retry = [i for i, sid in enumerate(ids) if should_retry(probs[sid])]
    _, _, pool, bank = load(elements)
    totals = Counter()
    start = perf_counter()
    with destination.open("x") as out, Pool(workers) as procs:
        for j, (sid, (chosen, rows, times)) in enumerate(procs.imap(worker, retry), 1):
            for name, state in chosen.items():
                selected[name][sid] = state
            totals.update(times)
            print(json.dumps([sid, rows], separators=(",", ":")), file=out)
            if j % 50 == 0 or j in (1, 10, len(retry)):
                print("retried", j, "seconds", perf_counter() - start, flush=True)
    print("CPU seconds", json.dumps(totals), flush=True)
    print("max worker RSS KiB", resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    for arm, predictions in selected.items():
        submit("retry_" + arm.lower(), predictions)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--training", type=Path, required=True)
    parser.add_argument("--workers", type=int, default=4)
    run(**vars(parser.parse_args()))
