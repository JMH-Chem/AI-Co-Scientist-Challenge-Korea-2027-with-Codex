"""Paired stress test with artificial stick spectra, no challenge files or structures.

This diagnoses pruning conditional on depth. It is NOT the challenge scorer.
"""

import argparse
import json
from collections import Counter
from concurrent.futures import ProcessPoolExecutor
from time import perf_counter

import numpy as np
from scipy.ndimage import gaussian_filter1d

from pxrd.common import GRID, STICK, WAVELENGTH
from pxrd.search.beam import search
from pxrd.search.count import component
from pxrd.search.physics import choose
from pxrd.search.ranking import Collect, Policy, merge, weak_peaks

HEIGHTS = (0.15, 0.30, 0.60)
ELEMENTS = frozenset({"Si", "O"})


class SameElements:
    """All distractors have the same element set. Chemistry cannot solve this task."""

    def __init__(self, n):
        self.n = n

    def __getitem__(self, i):
        return ELEMENTS

    def coverage(self, missing):
        return np.full(self.n, len(missing))


class Templates:
    """Use simple cubic Bragg positions and random intensities, not atomistic CIFs."""

    def __init__(self, rng, families=24, variants=6):
        hkl = np.indices((10, 10, 10)).reshape(3, -1)
        radii = np.sqrt(np.unique((hkl**2).sum(0)))[1:]
        rows = []
        for _ in range(families):
            a = rng.uniform(4.5, 8.0)
            q = radii * WAVELENGTH / (2 * a)
            angles = np.degrees(2 * np.arcsin(q[q < 0.7]))
            strength = rng.lognormal(0, 1.2, len(angles))
            strength /= strength.max()
            for _ in range(variants):
                bins = np.rint((angles * rng.normal(1, 0.00065) - 5) / 0.02).astype(int)
                amp = strength * rng.lognormal(0, 0.22, len(angles))
                sticks = np.zeros(len(GRID), dtype="f")
                sticks[bins] = amp
                norm = np.linalg.norm(gaussian_filter1d(sticks, 5, mode="constant"))
                entry = np.empty(len(angles), STICK)
                entry["bin"], entry["value"] = bins, amp / norm
                rows.append(entry)
        rng.shuffle(rows)
        sizes = np.array(list(map(len, rows)), dtype=np.int64)
        self.spans = np.column_stack([(sizes.cumsum() - sizes) * STICK.itemsize, sizes])
        self.data = np.concatenate(rows).view("u1")
        self.matrix = np.zeros((len(rows), len(GRID)), dtype="f")
        for s, r in zip(self.matrix, rows):
            s[r["bin"]] = r["value"]
        self.matrix = gaussian_filter1d(self.matrix, 5, axis=1, mode="constant")

    def dense(self, rows):
        return self.matrix[rows]


def numpy_project(data, spans, probes):
    """Portable reference implementation of the native projection for the fixture."""
    sticks = np.frombuffer(data, STICK)
    offsets = spans[:, 0] // STICK.itemsize
    if not np.array_equal(offsets, spans[:, 1].cumsum() - spans[:, 1]):
        raise ValueError("fixture requires the full contiguous bank")
    products = probes[sticks["bin"]] * sticks["value"][:, None]
    return np.add.reduceat(products, offsets, axis=0)


def case(seed, split, i):
    rng = np.random.default_rng([seed, split, i])
    bank = Templates(rng)
    ids = np.arange(len(bank.spans))
    truth = rng.choice(ids, 3 + i % 2, replace=False)
    sigma = rng.uniform(0.035, 0.105)
    zero = rng.normal(0, 0.01)
    doublet = rng.random() < 0.8
    curves = np.stack([component(j, bank, rng, doublet, sigma, zero) for j in truth])
    # Vary only the final component. Same noise realization, shifts and widths per pair.
    noise = rng.normal(0, rng.uniform(0.002, 0.012), len(GRID))
    strong = np.linspace(1, 0.65, len(truth) - 1) @ curves[:-1]
    ys = [np.maximum(0, strong + noise + h * curves[-1]).astype("f") for h in HEIGHTS]
    return (ELEMENTS, ids, SameElements(len(ids)), bank, ()), frozenset(truth), ys


def train_case(args):
    seed, i = args
    inputs, truth, scans = case(seed, 0, i)
    log = Collect()
    search(scans[i % 3], *inputs, project=numpy_project, width=32, policy=log)
    return list(log.labelled(truth.issuperset))


def trace_search(y, inputs, width, policy=None):
    trace, reserve = {}, []

    def record(depth, stage, rows):
        trace[depth, stage] = rows

    def save(depth, ranked):
        reserve.append(ranked)

    run = search(
        y, *inputs, width=width, policy=policy, observe=record, project=numpy_project, reserve=save
    )
    return run, trace, reserve


def diagnose(depths, trace, truth):
    """Post-hoc only. The protected rule-based paths may bypass the top-64 cutoff."""
    k = len(truth)
    correct = truth.issuperset
    if len(depths) >= k and any(correct(s.rows) for s in depths[k - 1]):
        return "retained"
    reason = "generate"
    for depth in range(1, k + 1):

        def ok(stage, d=depth):
            return any(correct(row) for row in trace.get((d, stage), []))

        if not ok("generate"):
            if depth == 1 or any(correct(r) for r in trace.get((depth - 1, "beam"), [])):
                reason = "generate"
        elif not ok("fit"):
            reason = "fit"
        elif depth == k:
            reason = "final"
        elif not ok("beam"):
            reason = "beam" if ok("top64") else "outside64"
    return reason


def init(policies):
    global models
    models = policies


def evaluate(args):
    seed, i = args
    inputs, truth, scans = case(seed, 1, i)
    bank = inputs[3]
    outcomes = []
    for height, y in zip(HEIGHTS, scans):
        start = perf_counter()
        first, trace_a, reserve_a = trace_search(y, inputs, 16)
        base_time = perf_counter() - start
        outcomes.append({"height": height, "weak": len(weak_peaks(y)[0])})
        cached = {}
        for name, policy in models.items():
            start = perf_counter()
            if name.endswith(("40", "80")):
                # Reuse exactly the search run of the corresponding B or D arm.
                reserve, trace, second_time = cached[name[:-2]]
                depths = merge(reserve_a, reserve, limit=int(name[-2:]))
                start -= second_time
            elif name == "A":
                depths, trace = first, trace_a
            else:
                second, trace, reserve = trace_search(y, inputs, 32, policy)
                if name + "80" in models or name + "40" in models:
                    cached[name] = (reserve, trace, perf_counter() - start)
                depths = merge(first, second)
            depth = len(truth)
            options = depths[depth - 1] if len(depths) >= depth else []
            winner = choose(y, options, bank)[0] if options else None
            elapsed = base_time + perf_counter() - start
            reason = diagnose(depths, trace, truth)
            if reason != "retained" and any(
                truth == frozenset(s.rows)
                for s in (first[depth - 1] if len(first) >= depth else [])
            ):
                reason = "final"
            exact = winner is not None and truth == frozenset(winner.rows)
            outcomes[-1][name] = (reason, exact, elapsed)
    return outcomes


def summarize(blocks, names):
    all_rows = [row for block in blocks for row in block]
    totals = {}
    for label in names:
        values = [row[label] for row in all_rows]
        stages = Counter(reason for reason, _, _ in values)
        totals[label] = dict(
            stages=stages,
            exact=sum(int(v[1]) for v in values),
            mean_ms=round(1000 * np.mean([v[2] for v in values]), 2),
            by_height={
                h: dict(
                    retained=sum(
                        int(row[label][0] == "retained") for row in all_rows if row["height"] == h
                    ),
                    exact=sum(int(row[label][1]) for row in all_rows if row["height"] == h),
                )
                for h in HEIGHTS
            },
        )
    comparisons = {}
    for a, b in [
        ("B", "A"),
        ("C", "B"),
        ("C", "E"),
        ("D", "B"),
        ("B80", "B"),
        ("D80", "D"),
        ("D80", "B80"),
        ("D", "D0"),
        ("B40", "B"),
        ("D40", "D"),
        ("B80", "B40"),
        ("D80", "D40"),
        ("D40", "B40"),
    ]:
        if a not in names or b not in names:
            continue
        result = {}
        for metric, index in [("retained", 0), ("exact", 1)]:

            def hit(entry, ix=index):
                return int(entry[0] == "retained" if ix == 0 else entry[1])

            d = np.array([[hit(r[a]) - hit(r[b]) for r in block] for block in blocks])
            # Resample entire triples, never treat a scan at each height as independent.
            rng = np.random.default_rng(42)
            boot = rng.choice(d.mean(1), size=(5000, len(d))).mean(1) * 100
            result[metric] = dict(
                gain=int((d > 0).sum()),
                loss=int((d < 0).sum()),
                diff_pp=round(100 * d.mean(), 2),
                ci_pp=np.round(np.percentile(boot, [2.5, 97.5]), 2).tolist(),
            )
        comparisons[f"{a}-{b}"] = result
    return dict(
        n=len(all_rows),
        per_arm=totals,
        paired=comparisons,
        median_weak=float(np.median([r["weak"] for r in all_rows])),
    )


def run(train, test, workers, seed, rank, sensitivity=False, test_seed=None):
    if test_seed is None:
        test_seed = seed
    if min(train, test, workers) < 1:
        raise ValueError("positive training/test sizes and workers are required")
    with ProcessPoolExecutor(workers) as pool:
        groups = [
            g
            for case_groups in pool.map(train_case, [(seed, i) for i in range(train)])
            for g in case_groups
        ]
    models = {"A": None, "B": None, "C": Policy(groups, seed=seed)}
    if sensitivity:
        models["B40"] = None
        models["B80"] = None
    if rank:
        models["D"] = Policy(groups, method="rank", seed=seed)
        if sensitivity:
            models["D40"] = None
            models["D80"] = None
            models["D0"] = Policy(groups, method="rank", weak=False, seed=seed)
    # Pre-specified ablation of C for this diagnostic, no tuning on test cases.
    models["E"] = Policy(groups, weak=False, seed=seed)
    with ProcessPoolExecutor(workers, initializer=init, initargs=(models,)) as pool:
        blocks = list(pool.map(evaluate, [(test_seed, i) for i in range(test)]))
    return dict(
        seed=seed,
        test_seed=test_seed,
        train=train,
        groups=len(groups),
        mixed=models["C"].mixed,
        positives=sum(int(y.sum()) for _, y in groups),
        candidates=sum(len(y) for _, y in groups),
        test_blocks=test,
        workers=workers,
        **summarize(blocks, models),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--train", type=int, default=240)
    parser.add_argument("--test", type=int, default=120)
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--seed", type=int, default=2027)
    parser.add_argument("--test-seed", type=int)
    parser.add_argument(
        "--sensitivity",
        action="store_true",
        help="compare 40/80 best fits and LambdaRank without weak features",
    )
    parser.add_argument("--rank", action="store_true", help="also run D (requires lightgbm)")
    print(json.dumps(run(**vars(parser.parse_args())), indent=2))
