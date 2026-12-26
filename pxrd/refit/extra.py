"""Test a redundant-element public phase at one depth beyond the automatic choice.

Only previously retrieved rows are eligible. The output contains either a
complete, add-one public hypothesis and its evidence, or a null decision.
Acquisition of labels or of a second copy of the catalogue is unnecessary.
"""

import argparse
import json
import math
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.library import SYMBOL
from pxrd.prototypes import adequacy, confirm, window
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit import contrast, run
from pxrd.refit.flexible import prior
from pxrd.refit.select import read

BINS = 8501
ORIGINAL_COST = math.log(BINS)
FIRST = 8
FINAL = 3


def threshold(size):
    if type(size) is not int or size < 1:
        raise ValueError("invalid catalogue size")
    return ORIGINAL_COST + 2 * math.log(1000 * size)


def chemical(db, rows):
    result = set()
    for key in rows:
        fields = db.execute("select numbers from systems where id=?", (key + 1,)).fetchone()
        if not fields:
            raise ValueError("unknown candidate structure")
        result.update(SYMBOL[i] for i in np.frombuffer(fields[0], "<i4"))
    return frozenset(result)


def proposals(log, original):
    """Use only candidates already in the frozen public search."""
    active = tuple(original)
    if not 1 <= len(active) <= 3 or len(set(active)) != len(active):
        raise ValueError("only one phase may be added")
    candidates = set()
    for depth, level in enumerate(log["levels"], 1):
        for rows in [level["rows"], *log["shortlist"][depth - 1]]:
            if len(set(rows)) != depth or len(rows) != depth or min(rows) < 0:
                raise ValueError("invalid public search group")
            candidates.update(rows)
    if len(candidates) > log["candidates"] or not candidates.issuperset(active):
        raise ValueError("invalid set of previously retrieved structures")
    return sorted(tuple(sorted((*active, row))) for row in candidates.difference(active))


def decide(start, end, terms, count):
    """Return evidence in units of deviance, or reject the entire challenge."""
    terms = np.asarray(terms, dtype=float)
    if (
        terms.shape != (BINS,)
        or not np.all(np.isfinite(terms))
        or not np.all(np.isfinite([start, end]))
    ):
        raise ValueError("nonfinite or incomplete profile")
    penalty = threshold(count)
    if end > adequacy.LIMIT or start - end <= max(penalty, window.FRACTION * (start - BINS)):
        return None
    total, outside = window.outside(terms)
    halves = [float(terms[i::2].sum()) for i in (0, 1)]
    if total <= penalty or outside <= ORIGINAL_COST or min(halves) <= 0:
        return None
    return dict(
        old=float(start),
        new=float(end),
        threshold=penalty,
        stressed=total,
        outside=outside,
        interleaved=halves,
    )


def comparison(scan, old, updated, new, count):
    if scan.counts != updated.counts or not np.array_equal(scan.y, updated.y):
        raise ValueError("incompatible exposure or detector")
    start, end = old.dev + prior(old.shape), new.dev + prior(new.shape)
    if end > adequacy.LIMIT or start - end <= threshold(count):
        return None
    variance = np.maximum((old.mean + new.mean) / 2, 0.3 / scan.counts) / scan.counts
    variance += (confirm.uncertainty(scan, old) + confirm.uncertainty(updated, new)) / 2
    terms = ((scan.y - old.mean) ** 2 - (scan.y - new.mean) ** 2) / variance
    return decide(start, end, terms, count)


def shortlist(scan, groups, shape):
    initial = contrast.fixed_ranking(scan, groups, shape)[:FIRST]
    fits = [scan.fit(group, shape) for group in initial]
    best = sorted((f for f in fits if f.active), key=lambda f: (f.dev, f.rows))[:FINAL]
    refined = [scan.polish(f.rows, shape, steps=4) for f in best]
    return min((f for f in refined if f.active), key=contrast.score, default=None)


def add(y, symbols, db, log, base, balanced=None):
    validate_decisions(log, base)
    previous = base["original"]
    k = len(previous)
    level = log["levels"][k - 1]
    if balanced is not None:
        if list(balanced["original"]) != previous:
            raise ValueError("FB and public anchor disagree")
        if base["model"] is None and sorted(previous) != sorted(balanced["balanced"]):
            return None, Counter(preserve_fb=1)
    if k == 4 or level["missing"] or not level["active"]:
        return None, Counter(ineligible=1)
    if chemical(db, previous) != symbols:
        raise ValueError("public anchor does not cover all input elements")
    groups = proposals(log, previous)
    if not groups:
        return None, Counter(no_options=1)
    scan = confirm.setup(y, db)
    old = confirm.incumbent(scan, level)
    if not old.active:
        return None, Counter(inactive=1)
    stats = Counter(searched=1, candidates=len(groups))
    winner = shortlist(scan, groups, old.shape)
    if winner is None:
        return None, stats
    evidence = comparison(scan, old, scan, winner, log["candidates"])
    if evidence is None:
        return None, stats
    stats["public"] = 1
    if winner.rows not in groups or chemical(db, winner.rows) != symbols:
        raise ValueError("added phase changed the measured elements or parents")
    incumbent = None
    if base["model"] is not None:
        other = confirm.setup(y, db)
        fit = confirm.indexed(other, base["model"])
        incumbent = comparison(other, fit, scan, winner, log["candidates"])
        if incumbent is None:
            return None, stats
        stats["over_generated"] = 1
    stats["added"] = 1
    return dict(rows=winner.rows, public=evidence, generated=incumbent), stats


def anchor(log, selection):
    rows = selection["gated"]
    if not 1 <= len(rows) <= len(log["levels"]):
        raise ValueError("incorrect automatic depth")
    item = dict(original=rows, dev=log["levels"][len(rows) - 1]["dev"], model=None)
    validate_decisions(log, item)
    return item


def task(i):
    sid = ids[i]
    log = logs[sid]
    base = anchor(log, records[sid]) if only_public else records[sid]
    choice, stats = add(data[i], elements[i], run.db, log, base, balanced.get(sid))
    return sid, choice, stats


def predict(args):
    global ids, elements, data, logs, only_public, records, balanced
    ids, elements, data = run.read(args.inputs)
    logs = read(args.fits)
    records = read(args.base)
    only_public = args.public
    if only_public and args.fb is not None:
        raise ValueError("the independent public trial has no FB stage")
    balanced = {} if args.fb is None else read(args.fb)
    if (
        not ids
        or set(ids) != logs.keys()
        or logs.keys() != records.keys()
        or (args.fb is not None and logs.keys() != balanced.keys())
        or args.workers < 1
    ):
        raise ValueError("inconsistent observations or worker count")
    totals, start = Counter(), time.monotonic()
    with args.output.open("x") as f, Pool(args.workers, initializer=run.startup) as pool:
        for j, (sid, trial, stats) in enumerate(pool.imap(task, range(len(ids))), 1):
            if sid != ids[j - 1]:
                raise ValueError("changed prediction order")
            totals.update(stats)
            print(json.dumps([sid, trial], allow_nan=False, separators=(",", ":")), file=f)
            if j in (1, 10, len(ids)) or j % 200 == 0:
                print(j, dict(totals), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs", "fits", "base", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--public", action="store_true")
    p.add_argument("--fb", type=Path)
    predict(p.parse_args())
