"""Optional second pass on an existing expanded search run. No validation labels."""

import argparse
import json
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
from time import perf_counter

import numpy as np
from scipy.ndimage import gaussian_filter1d

from pxrd.common import read_inputs
from pxrd.search.beam import search
from pxrd.search.count import mixture
from pxrd.search.physics import choose
from pxrd.search.ranking import Collect, Policy, merge
from pxrd.search.stages import beams, submit


def should_retry(probs):
    p = np.asarray(probs, dtype=float)
    if p.shape != (4,) or (p < 0).any() or not np.isclose(p.sum(), 1):
        raise ValueError("expected probabilities for 1, 2, 3 and 4 phases")
    return bool(p[2:].sum() >= 0.5)


def keys(paths):
    result = []
    for path in paths:
        stem = Path(path).stem
        if not stem.startswith("union_") or int(stem[6:]) < 1:
            raise ValueError("requires one-based expanded DB IDs")
        result.append(int(stem[6:]) - 1)
    return tuple(result)


def training_worker(samples, elements, pool, bank, local=False):
    """Open the SQLite connection inside each worker and reuse its local caches."""
    from pymatgen.analysis.structure_matcher import StructureMatcher

    from pxrd.coverage import distinct_match
    from pxrd.library import connect, get_structure

    db = connect()
    matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)

    @lru_cache(maxsize=8192)
    def formula(i):
        return db.execute("select formula from systems where id=?", (i + 1,)).fetchone()[0]

    @lru_cache(maxsize=512)
    def structure(i):
        return get_structure(db, i + 1)

    @lru_cache(maxsize=32768)
    def same(i, j):
        return i == j or (formula(i) == formula(j) and matcher.fit(structure(i), structure(j)))

    def example(i):
        row = samples[i]
        y = mixture(row, bank, np.random.default_rng(2027 + i))
        cand = pool[i]
        log = Collect(local=local)
        search(y, elements[i], cand, pool.sets(i, cand, bank), bank, (), width=32, policy=log)

        def correct(part):
            if len(part) > len(row):
                return False
            return distinct_match([[k for k in row if same(k, j)] for j in part])

        return list(log.labelled(correct))

    return example, db


def _init_training(*args):
    global _example
    _example, _ = training_worker(*args)


def _training_case(index):
    return _example(index)


def training_groups(training, workers=1, *, local=False):
    """Use only pre-split public catalogue rows to synthesize model training scans."""
    from pxrd.expand.sparse import load

    draws = json.loads(training.read_text())
    _, _, catalog, bank = load([])
    if not draws:
        raise ValueError("empty training manifest")
    samples = []
    for row in draws:
        if not (
            1 <= len(row) <= 4
            and len(set(row)) == len(row)
            and all(type(x) is int and 1 <= x <= len(bank.groups) for x in row)
        ):
            raise ValueError("use 1 to 4 different one-based IDs per public synthetic sample")
        samples.append(tuple(sorted(k - 1 for k in row)))
    elements = [frozenset.union(*(catalog.labels[bank.groups[k]] for k in row)) for row in samples]
    del catalog, bank
    _, _, pool, bank = load(elements)
    args = samples, elements, pool, bank, local
    groups = []
    if workers == 1:
        example, db = training_worker(*args)
        try:
            for i in range(len(samples)):
                groups.extend(example(i))
        finally:
            db.close()
    else:
        # Keep case order and RNG streams invariant to worker scheduling.
        with Pool(workers, initializer=_init_training, initargs=args) as procs:
            for i, case in enumerate(procs.imap(_training_case, range(len(samples))), 1):
                groups.extend(case)
                if i % 100 == 0:
                    print("training cases", i, flush=True)
    return groups


def train(training, arm, workers=1):
    groups = training_groups(training, workers=workers)
    method = "rank" if arm in ("D", "D0") else "extra"
    model = Policy(groups, method=method, weak=arm in ("C", "D"))
    print("synthetic groups / mixed groups:", len(groups), model.mixed, flush=True)
    return model


def retry_depths(y, elements, cand, sets, bank, initial, first, arm, model):
    args = y, elements, cand, sets, bank, initial
    if not arm.endswith(("40", "80")):
        return merge(first, search(*args, width=32, policy=model))

    # Recover the candidates dropped before beam.jsonl was written. Only the
    # final shortlist changes: the original and retry paths are not widened.
    pools = [[], []]
    again = search(*args, reserve=lambda d, states: pools[0].append(states))
    if [[s.rows for s in layer] for layer in again] != [[s.rows for s in layer] for layer in first]:
        raise ValueError("cannot reproduce the frozen A shortlist in this environment")
    search(*args, width=32, policy=model, reserve=lambda d, states: pools[1].append(states))
    return merge(*pools, limit=int(arm[-2:]))


def run(arm, training=None):
    from pxrd.expand.sparse import load

    name = "retry_" + arm.lower()
    out = Path(name + ".jsonl")
    if out.exists() or (Path("runs") / name).exists():
        raise FileExistsError("use a fresh output path for this arm")
    if not Path("expanded.db").is_file():
        raise FileNotFoundError("expanded.db")
    model = None
    if not arm.startswith("B"):
        if training is None:
            raise ValueError("supply --training with a public synthetic training manifest")
        model = train(training, arm[0] if arm.endswith(("40", "80")) else arm)

    ids, elements, profiles = read_inputs()
    probs = json.loads(Path("count_probs.json").read_text())
    auto = json.loads(Path("runs/auto/predictions.json").read_text())
    direct = json.loads(Path("runs/pursuit/predictions.json").read_text())
    original = beams()
    if any(set(d) != set(ids) for d in [original, auto, probs, direct]):
        raise ValueError("inconsistent run IDs")
    _, _, pool, bank = load(elements)
    with np.load("pxrd-challenge/inputs/profiles.npz") as z:
        observed = gaussian_filter1d(z["profiles"].astype(float), 1, axis=1)[:, ::2].copy()
    selected = {}
    retried = 0
    start = perf_counter()
    with out.open("x", encoding="utf-8") as stream:
        for i, sid in enumerate(ids):
            depth = len(auto[sid])
            depths = original[sid]
            if not 1 <= depth <= len(depths) or depths[depth - 1][0].rows != keys(auto[sid]):
                raise ValueError("inconsistent frozen count or beam")
            if should_retry(probs[sid]):
                retried += 1
                cand = pool[i]
                initial = keys(direct[sid])
                if not np.isin(initial, cand).all():
                    raise ValueError("different candidate bank")
                depths = retry_depths(
                    profiles[i],
                    elements[i],
                    cand,
                    pool.sets(i, cand, bank),
                    bank,
                    initial,
                    depths,
                    arm,
                    model,
                )
            selected[sid], _ = choose(observed[i], depths[depth - 1], bank)
            print(json.dumps([sid, depths], separators=(",", ":")), file=stream)
    print("arm / retried / total / seconds:", arm, retried, len(ids), perf_counter() - start)
    submit(name, selected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("arm", choices=["B", "C", "D", "E", "D0", "B40", "B80", "D40", "D80"])
    parser.add_argument("--training", type=Path)
    run(**vars(parser.parse_args()))
