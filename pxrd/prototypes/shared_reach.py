"""Measure only elemental support on the locked 145 masked searches."""

import gzip
import hashlib
import json
from collections import Counter
from contextlib import closing
from pathlib import Path

from pxrd.library import connect, get_structure
from pxrd.prototypes import selection_stats, selection_trace, shared
from pxrd.prototypes.parent_coverage import FROZEN
from pxrd.refit import run
from pxrd.refit.lineup import digest
from pxrd.refit.select import read
from pxrd.refit.withhold import omit

TRACE = "4e4234646509ba3fdfb72e50ca042cd2dc808491f314b7cdfb7086b7782860f6"


def prepare(db):
    if any(digest(Path(f)) != pin for f, pin in selection_trace.PINNED.items()):
        raise ValueError("unexpected inputs")
    ids, elements, _ = run.read(selection_trace.INPUTS)
    selection_stats.sealed(selection_stats.FILE, TRACE, ids)
    baseline = read(Path(selection_trace.SOURCE))
    plans = {}
    hashed = hashlib.sha256()
    with gzip.open(selection_stats.FILE) as records:
        for i, (expected, support) in enumerate(zip(ids, elements, strict=True)):
            sid, trace = json.loads(records.readline())
            if expected != sid:
                raise ValueError("misaligned trace")
            if trace is None:
                continue
            model = baseline[sid]["model"]
            options = shared.requests(db, model, support)
            hashed.update(selection_trace.line(sid, [shared.order(g) for g in options]))
            plans[i] = model, options
    if len(plans) != 145:
        raise ValueError("unexpected search count")
    return plans, hashed.hexdigest()


def report(db, plans):
    if digest(selection_stats.TRUTH) != FROZEN[str(selection_stats.TRUTH)]:
        raise ValueError("unexpected synthetic draw")
    truth = json.loads(selection_stats.TRUTH.read_bytes())
    stats = Counter()
    hidden = omit(truth)
    for i, (model, options) in plans.items():
        stats["active"] += 1
        stats["enabled"] += int(bool(options))
        stats["requests"] += len(options)
        stats["largest"] = max(stats["largest"], len(options))
        if hidden[i] in model["parents"] or hidden[i] not in truth[i]:
            raise ValueError("incorrect omission")
        if sorted(model["parents"]) != sorted(set(truth[i]) - {hidden[i]}):
            continue
        stats["parents"] += 1
        target = frozenset(get_structure(db, hidden[i] + 1).symbol_set)
        previous = frozenset(model["elements"])
        stats["previous"] += int(target == previous)
        if target in options:
            if target == previous:
                raise ValueError("duplicated original")
            stats["extra"] += 1
            diff = len(target) - len(previous)
            stats[{-1: "drop", 0: "exchange", 1: "add"}[diff]] += 1
    return stats


if __name__ == "__main__":
    with closing(connect()) as db:
        plans, pin = prepare(db)
        print(json.dumps({"plan": pin, "counts": report(db, plans)}, sort_keys=True))
