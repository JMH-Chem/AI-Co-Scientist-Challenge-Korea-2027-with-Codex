"""Evaluate all six frozen J submissions together, once. Report aggregates only."""

import argparse
import json
from collections import Counter, defaultdict
from contextlib import closing
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.common import WAVELENGTH
from pxrd.expand import audit
from pxrd.library import SYMBOL, connect
from pxrd.refit import novelty, partial, transfer
from pxrd.refit import weak_pairs as wp

ARMS = ("P", "RM", "F", "FB", "WINDOW", "VARIANTS")
SEED = 20721119
DRAWS = 10000


def validate(cases, markers, size=wp.N):
    """Check true source, count, presence, switch and reuse across every exposure."""
    if len(cases) != len(markers) or len(cases) != size * len(wp.CONDITIONS):
        raise ValueError("incomplete panel")
    blocks = defaultdict(dict)
    for case, (i, context, power, target) in zip(cases, markers):
        key = context, power
        if (
            type(i) is not int
            or not 0 <= i < size
            or type(power) is not int
            or key not in wp.CONDITIONS
            or key in blocks[i]
            or len(case) != 2 + i % 2 + bool(power)
            or any(
                type(x) is not int or not transfer.START <= x < transfer.END
                for x in [target, *case]
            )
            or (power and case[0] != target)
            or (not power and target in case)
        ):
            raise ValueError("invalid exposure")
        blocks[i][key] = case if power else [target, *case]
    used, layouts = set(), []
    for i in range(size):
        block = blocks[i]
        shared, unique = block["shared", 0], block["unique", 1]
        layout = [*shared[:3], unique[2], *shared[3:]]
        if (
            len(set(layout)) != len(layout)
            or used.intersection(layout)
            or shared[:2] != unique[:2]
            or shared[3:] != unique[3:]
            or any(rows != (shared if c == "shared" else unique) for (c, _), rows in block.items())
        ):
            raise ValueError("unexpected change within or between blocks")
        used.update(layout)
        layouts.append(layout)
    return layouts


def check_sources(layouts, cases, samples):
    fields, seen = {}, set()
    with closing(connect()) as db:
        for layout in layouts:
            for i in layout:
                source, formula, z = db.execute(
                    "select source,formula,numbers from systems where id=?", (i + 1,)
                ).fetchone()
                if source not in transfer.OLD or formula in seen:
                    raise ValueError("repeated or unknown composition")
                seen.add(formula)
                fields[i] = frozenset(SYMBOL[e] for e in np.frombuffer(z, "<i4"))
            wp.contexts([wp.Row(i, fields[i], ()) for i in layout])
    for j, (case, sample) in enumerate(zip(cases, samples, strict=True)):
        elements = sorted(set().union(*(fields[i] for i in case)), key=SYMBOL.index)
        if sample != dict(sample_id=wp.sid(j), elements=elements, wavelength_angstrom=WAVELENGTH):
            raise ValueError("unexpected input sample")


def compare(refs, predicted, absent=None):
    matrix = [[partial.match(r, p) for p in predicted] for r in refs]
    n, certain, possible = partial.matching(matrix)
    counts = Counter(
        n=1,
        exact=int(n == len(refs) == len(predicted)),
        under=int(len(predicted) < len(refs)),
        over=int(len(predicted) > len(refs)),
    )
    if absent is None:
        counts.update(certain=int(0 in certain), ambiguous=int(0 in possible - certain))
    else:
        counts["absent_fp"] = int(any(partial.match(absent, p) for p in predicted))
    return counts


def evaluate(job):
    case, marker, paths = job
    i, context, power, target = marker
    refs = [audit.parse(row + 1) for row in case]
    absent = audit.parse(target + 1) if not power else None
    scores = {}
    for name in ARMS:
        root, files = paths["j-" + name]
        scores[name] = compare(refs, [transfer.submitted(root, path) for path in files], absent)
    return i, context, power, scores


def exact_p(diffs):
    """Two-sided sign flips of whole blocks. Count all assignments with integer arithmetic."""
    observed = abs(sum(diffs))
    freq = Counter({0: 1})
    for d in diffs:
        nxt = Counter()
        for value, n in freq.items():
            nxt[value + abs(d)] += n
            nxt[value - abs(d)] += n
        freq = nxt
    return sum(n for v, n in freq.items() if abs(v) >= observed) / (2 ** len(diffs))


def primary(changes):
    size = len(changes)
    if (
        size == 0
        or size % 2
        or any(set(pair) != {1, 3} or not set(pair.values()) <= {-1, 0, 1} for pair in changes)
    ):
        raise ValueError("incomplete or invalid paired differences")
    diffs = [sum(pair.values()) for pair in changes]
    rng = np.random.default_rng(SEED)
    aggregates = np.zeros(DRAWS, dtype=np.int64)
    histogram = {}
    for j in range(2):
        values = diffs[j::2]
        histogram[str(3 + j)] = {str(d): values.count(d) for d in range(-2, 3)}
        aggregates += rng.choice(values, (DRAWS, len(values))).sum(axis=1)
    return dict(
        n=2 * size,
        gain=sum(v == 1 for pair in changes for v in pair.values()),
        loss=sum(v == -1 for pair in changes for v in pair.values()),
        delta=sum(diffs),
        delta_pp=100 * sum(diffs) / (2 * size),
        ci_pp=(np.percentile(aggregates, [2.5, 97.5]) * (100 / (2 * size))).tolist(),
        p=exact_p(diffs),
        histogram=histogram,
    )


def summarize(records, size=wp.N):
    changes = [{} for _ in range(size)]
    totals, seen = {}, set()
    for i, context, power, scores in records:
        key = i, context, power
        if key in seen or (context, power) not in wp.CONDITIONS or not 0 <= i < size:
            raise ValueError("unexpected or repeated result")
        seen.add(key)
        if context == "shared" and power in (1, 3):
            changes[i][power] = scores["F"]["exact"] - scores["RM"]["exact"]
        for group in ("all", f"{context}-{power}", f"{context}-{power}-k{3 + i % 2}"):
            by_arm = totals.setdefault(group, {})
            for arm in ARMS:
                by_arm.setdefault(arm, Counter()).update(scores[arm])
    if len(seen) != size * len(wp.CONDITIONS):
        raise ValueError("incomplete evaluation")
    return dict(primary=primary(changes), groups=totals)


def score(folder, draw, frozen, workers):
    if transfer.digest(Path("union.sha256")) != novelty.J_HASH or workers < 1:
        raise ValueError("expected the J bank and positive number of workers")
    transfer.verify_draw(folder, draw)
    panel = folder / "frozen.json"
    if transfer.digest(panel) != frozen or json.loads(panel.read_bytes()) != transfer.bank_exports(
        folder / "j", "j", ARMS
    ):
        raise ValueError("unregistered submissions")
    cases = json.loads((folder / "cases.json").read_bytes())
    markers = json.loads((folder / "markers.json").read_bytes())
    layouts = validate(cases, markers)
    check_sources(layouts, cases, json.loads((folder / "inputs/samples.json").read_bytes()))
    ids = [wp.sid(i) for i in range(wp.SIZE)]
    jobs = transfer.comparison_jobs(folder, cases, markers, ids, {"j": ARMS})
    with Pool(workers, initializer=audit.setup) as pool:
        return summarize(pool.imap(evaluate, jobs, chunksize=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("draw")
    p.add_argument("frozen")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    print(json.dumps(score(args.folder, args.draw, args.frozen, args.workers), indent=2))
