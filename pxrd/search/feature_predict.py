"""Blind 3- and 4-phase shortlists for the held-out peak-feature study."""

import argparse
import gzip
import json
import resource
from collections import Counter
from multiprocessing import Pool
from pathlib import Path
from time import perf_counter, process_time

import numpy as np
from scipy.ndimage import gaussian_filter1d

from pxrd.common import read_inputs
from pxrd.expand.sparse import load
from pxrd.refit.lineup import digest
from pxrd.search import feature_draw as draw
from pxrd.search import ranking
from pxrd.search.beam import selection
from pxrd.search.guided import guided_search
from pxrd.search.paired import reserve
from pxrd.search.physics import choose
from pxrd.search.retry import training_groups

LEARNED = {
    "C0": ("extra", False, False),
    "C40": ("extra", True, False),
    "D0": ("rank", False, False),
    "D40": ("rank", True, False),
    "LOCAL40": ("rank", True, True),
}
ARMS = ("B40", "B80", *LEARNED, "D80", "U80", "W80")
DEPTHS = (3, 4)
ARCHIVE = "shortlists.jsonl.gz"


def policies(workers):
    groups = training_groups(Path("rank_train.json"), workers, local=True)
    if len(groups) != 3600:
        raise ValueError("unexpected training group count")
    result = {}
    for name, (method, weak, local) in LEARNED.items():
        policy = ranking.Policy(groups, method, weak, local=local)
        if policy.mixed != 1237:
            raise ValueError("changed training candidates")
        result[name] = policy
        print("trained", name, policy.cols, len(groups), policy.mixed, flush=True)
    return result


def shortlist(y, raw, inputs, models):
    """Keep the same first pass and a common unlabeled instrument estimate."""
    if tuple(models) != tuple(LEARNED):
        raise ValueError("missing beam policy")
    timing = {}
    start = process_time()
    initial, first = reserve(inputs, y, 16)
    k = min(range(len(initial)), key=lambda i: selection(initial[i][0]))
    timing["initial"] = process_time() - start
    start = process_time()
    incumbent, response = choose(raw, initial[k], inputs[3])
    timing["instrument"] = process_time() - start
    layers = {}
    for arm, model in (("B40", None), *models.items()):
        start = process_time()
        _, extra = reserve(inputs, y, 32, model)
        ranked = ranking.merge(first, extra, limit=80)
        layers[arm] = [level[:40] for level in ranked]
        if arm in ("B40", "D40"):
            layers[arm[0] + "80"] = ranked
        timing["search_" + arm] = process_time() - start
    for name in ("U80", "W80"):
        start = process_time()
        layers[name] = guided_search(
            y, raw, inputs, response, name == "W80", layers["B80"], incumbent
        )
        timing["search_" + name] = process_time() - start
    result = {}
    for name in ARMS:
        start = process_time()
        values = []
        for depth in DEPTHS:
            row = layers[name][depth - 1] if depth <= len(layers[name]) else []
            best = choose(raw, row, inputs[3])[0].rows if row else None
            values.append(([s.rows for s in row], best))
        result[name] = values
        timing["select_" + name] = process_time() - start
    return result, timing, response is None


def predict(i):
    candidates = pool[i]
    inputs = elements[i], candidates, pool.sets(i, candidates, bank), bank, ()
    return ids[i], *shortlist(profiles[i], observed[i], inputs, models)


def run(folder, pin, workers):
    global models, ids, elements, profiles, observed, pool, bank
    output = folder / ARCHIVE
    if workers < 1 or output.exists():
        raise ValueError("expected a new output and positive workers")
    draw.verify_draw(folder, pin)
    draw.verify_bank()
    models = policies(workers)
    ids, elements, profiles = read_inputs(folder / "inputs")
    if ids != [f"features-{i:04}" for i in range(draw.SIZE)]:
        raise ValueError("unexpected panel")
    with np.load(folder / draw.INPUTS[1]) as arrays:
        observed = gaussian_filter1d(arrays["profiles"].astype(float), 1, axis=1)[:, ::2].copy()
    _, _, pool, bank = load(elements)
    totals = Counter()
    missing = 0
    start = perf_counter()
    with (
        output.open("xb") as raw,
        gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0, compresslevel=4) as saved,
        Pool(workers) as procs,
    ):
        for j, (sid, rows, times, absent) in enumerate(procs.imap(predict, range(len(ids))), 1):
            if sid != ids[j - 1]:
                raise ValueError("misordered predictions")
            missing += int(absent)
            totals.update(times)
            saved.write(
                (json.dumps([sid, rows], allow_nan=False, separators=(",", ":")) + "\n").encode()
            )
            if j in (1, 10) or j % 50 == 0:
                print(j, round(perf_counter() - start, 1), flush=True)
    draw.verify_draw(folder, pin)
    print("CPU seconds", json.dumps(totals, sort_keys=True))
    print("max child RSS KiB", resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss)
    print("no initial instrument", missing)
    print(ARCHIVE, digest(output))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("pin")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    run(args.folder, args.pin, args.workers)
