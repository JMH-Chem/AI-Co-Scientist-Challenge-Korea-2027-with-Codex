"""Generate length 1..4 beams using only observed profiles and input chemistry."""

import argparse
import json
import os
import time
from multiprocessing import Pool
from pathlib import Path
from typing import NamedTuple

import numpy as np
import pxrd_cpu
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import nnls

from pxrd.common import read_inputs
from pxrd.expand.sparse import load
from pxrd.select import normalized

WIDTH = 16
FINALISTS = 32
MAX_COUNT = 4


class State(NamedTuple):
    # Internal row numbers are zero-based. SQLite keys are row number + 1.
    rows: tuple[int, ...]
    coef: tuple[float, ...]
    loss: float
    missing: int
    overlap: int


def order(state):
    # At a given depth, complete chemistry is mandatory whenever attainable.
    return (bool(state.missing), state.loss + 0.14 * state.missing, state.rows)


def complexity(state):
    # Energy units after L2 normalization. Penalize extra phases, and additions
    # that repeat elements instead of explaining new elemental evidence.
    n = len(state.rows)
    return 0.026 * (n - 1) + 0.015 * state.overlap + 0.045 * (n > 1)


def selection(state):
    return (bool(state.missing), state.loss + 0.14 * state.missing + complexity(state), state.rows)


def leaders(x, n):
    if len(x) <= n:
        return np.arange(len(x))
    return np.argpartition(x, -n)[-n:]


def expand(parents, residuals, candidates, sets, symbols, elements, data, spans):
    # A single pass over ALL eligible structures per depth. Top residual scores,
    # top coverage-aware scores, and closures of the element set are combined.
    blurred = gaussian_filter1d(residuals, 5, axis=1, mode="constant")
    projection = pxrd_cpu.project(data, spans, np.ascontiguousarray(blurred.T, dtype="f")).T.copy()
    proposals = set()
    for parent, raw in zip(parents, projection):
        missing = elements.difference(*(symbols[i] for i in parent))
        if parent:
            raw[np.searchsorted(candidates, parent)] = -np.inf
        idx = leaders(raw, 20 if parent else 48)
        if missing:
            new = sets.coverage(missing)
            bonus = raw + 0.065 * new
            idx = np.union1d(idx, leaders(bonus, 12 if parent else 32))
            closers = np.flatnonzero(new == len(missing))
            if len(closers):
                idx = np.union1d(idx, closers[leaders(raw[closers], 10 if parent else 36)])
        for j in idx:
            if np.isfinite(raw[j]):
                proposals.add(tuple(sorted((*parent, int(candidates[j])))))
    return proposals


def fit(states, required, query, refs, symbols, elements):
    """Fully refit the weights of every candidate combination at this depth.

    Positive least-squares solutions equal NNLS. A nonpositive coefficient
    collapses to a lower-dimensional face, which we discard for this depth.
    Keep the original proposal as a fallback even if it lies on a face.
    """
    rows = sorted(states)
    if not rows:
        return []
    length = len(rows[0])
    unique, local = np.unique(rows, return_inverse=True)
    local = local.reshape(len(rows), length)
    x = np.stack([refs[i] for i in unique])
    gram = x @ x.T
    b = (x @ query)[local].astype(float)
    matrices = gram[local[:, :, None], local[:, None, :]].astype(float)
    matrices += np.eye(length) * 1e-6
    coef = np.linalg.solve(matrices, b[:, :, None])[:, :, 0]
    loss = np.maximum(0, 1 - np.sum(b * coef, axis=1))
    active = (coef > 0.0005).all(axis=1)
    result = []
    for j, row in enumerate(rows):
        if not active[j]:
            if row != required:
                continue
            coef[j], r = nnls(x[local[j]].T, query)
            loss[j] = r * r
        parts = [symbols[i] for i in row]
        used = frozenset.union(*parts)
        result.append(
            State(
                row,
                tuple(coef[j].tolist()),
                float(loss[j]),
                len(elements - used),
                sum(map(len, parts)) - len(used),
            )
        )
    return result


def predict(state, refs):
    return np.asarray(state.coef, dtype="f") @ np.stack([refs[i] for i in state.rows])


def diversify(states, refs):
    # Very similar database structures can exhaust a beam. Use the fitted
    # signal to avoid spending all outgoing branches on the same residual.
    chosen = []
    unit = []
    rest = []
    for state in states:
        signal = predict(state, refs)
        v = normalized(signal)
        if any(u @ v > 0.998 for u in unit):
            rest.append((state, signal))
        else:
            unit.append(v)
            chosen.append((state, signal))
        if len(chosen) >= WIDTH:
            break
    return (chosen + rest)[:WIDTH]


def search(y, elements, candidates, sets, bank, direct):
    query = normalized(y)
    spans = bank.spans[candidates]
    parents = [()]
    residuals = query[None, :]
    symbols = {}
    refs = {}
    outputs = []
    for depth in range(1, MAX_COUNT + 1):
        proposals = expand(
            parents, residuals, candidates, sets, symbols, elements, bank.data, spans
        )
        required = tuple(sorted(direct[:depth])) if depth <= len(direct) else None
        if required:
            proposals.add(required)
        fresh = sorted({r for row in proposals for r in row}.difference(refs))
        if fresh:
            for j, v, label in zip(fresh, bank.dense(fresh), np.searchsorted(candidates, fresh)):
                refs[j] = v
                symbols[j] = sets[label]
        states = fit(proposals, required, query, refs, symbols, elements)
        if not states:
            break
        ranked = sorted(states, key=order)
        finalists = ranked[:FINALISTS]
        # Preserve a few compositions with less overlap as alternatives for physical rescoring.
        for item in sorted(states, key=selection)[:8]:
            if item not in finalists:
                finalists.append(item)
        outputs.append(finalists)
        if depth < MAX_COUNT:
            states.sort(key=lambda s: (s.loss + 0.026 * s.missing, s.rows))
            beam = diversify(states, refs)
            parents = [s.rows for s, _ in beam]
            residuals = np.array([query - z for _, z in beam], dtype="f")
    return outputs


def worker(i):
    candidates = pool[i]
    expected = np.searchsorted(candidates, directs[i])
    if not np.array_equal(candidates[expected], directs[i]):
        raise ValueError("baseline uses a different candidate bank")
    sets = pool.sets(i, candidates, bank)
    results = search(profiles[i], element_sets[i], candidates, sets, bank, directs[i])
    assert len(results) >= len(directs[i])
    return ids[i], results


def main(workers, limit):
    global ids, element_sets, profiles, pool, bank, directs
    ids, element_sets, profiles = read_inputs()
    _, _, pool, bank = load(element_sets)
    base = json.loads(Path("runs/pursuit/predictions.json").read_text())
    assert set(ids) == set(base)
    directs = [tuple(int(Path(f).stem.split("union_")[1]) - 1 for f in base[s]) for s in ids]
    path = Path("beam.jsonl" if limit is None else "pilot.jsonl")
    t = time.monotonic()
    with path.open("w") as out, Pool(workers) as procs:
        for j, row in enumerate(procs.imap_unordered(worker, range(len(ids[:limit]))), 1):
            print(json.dumps(row, separators=(",", ":")), file=out, flush=True)
            if j % 100 == 0 or j in (1, 10, 50):
                print(j, round(time.monotonic() - t, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=int(os.environ.get("JOBS", "4")))
    p.add_argument("--limit", type=int)
    a = p.parse_args()
    main(a.workers, a.limit)
