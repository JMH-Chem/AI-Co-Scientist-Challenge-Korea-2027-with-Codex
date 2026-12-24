"""Synthetic evaluation in a process separate from candidate generation."""

import argparse
import json
from collections import Counter
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

from pxrd.coverage import distinct_match
from pxrd.expand import audit


@lru_cache(maxsize=4096)
def formula(row):
    return audit.db.execute("select formula from systems where id=?", (row + 1,)).fetchone()[0]


def equivalent(target):
    ratios = sorted(map(formula, target))

    @lru_cache(maxsize=None)
    def single(a, b):
        return a == b or (
            formula(a) == formula(b) and audit.matcher.fit(audit.parse(a + 1), audit.parse(b + 1))
        )

    @lru_cache(maxsize=None)
    def answer(row):
        if len(row) != len(target):
            return False
        if sorted(row) == sorted(target):
            return True
        if sorted(map(formula, row)) != ratios:
            return False
        return distinct_match([[b for b in row if single(a, b)] for a in target])

    return answer


def records(path, require=None):
    data = {}
    with path.open() as f:
        for line in f:
            sid, value = json.loads(line)
            if sid in data:
                raise ValueError("duplicate sample")
            data[sid] = value
    if require is not None and set(require) != set(data):
        raise ValueError("incomplete predictions")
    return data


def compare(task):
    target, meta, record, choices = task
    k = len(target)
    matches = equivalent(target)
    counts = Counter(total=1)
    for key in ("uniform", "direct", "shortlist"):
        if key not in record:
            continue
        pool = record[key][k - 1] if k <= len(record[key]) else []
        counts[key + "_retained"] = int(any(matches(tuple(r)) for r in pool))
        counts[key + "_exact"] = int(target in pool)
        counts[key + "_first"] = int(bool(pool) and matches(tuple(pool[0])))
        counts[key + "_budget"] = len(pool)
    levels = record["levels"]
    for key in ("wls", "rows"):
        chosen = levels[k - 1][key] if k <= len(levels) else []
        counts[key + "_oracle_depth"] = int(matches(tuple(chosen)))
        counts[key + "_id"] = int(chosen == target)
    for name, item in choices.items():
        counts[name + "_count"] = int(len(item) == k)
        counts[name + "_ok"] = int(matches(tuple(item)))
        counts[name + "_id"] = int(item == target)
    return k, ("stress" if meta["stress"] else "standard"), counts


def report(path, manifest, predictions=None, workers=4):
    target = json.loads(manifest.read_text())
    meta = json.loads(manifest.with_name(manifest.stem + "-meta.json").read_text())
    ids = [f"{manifest.stem}-{i:05}" for i in range(len(target))]
    recs = records(path, ids)
    choices = records(predictions, ids) if predictions else {}
    if len(meta) != len(target):
        raise ValueError("metadata length")
    tasks = ((t, m, recs[sid], choices.get(sid, {})) for sid, t, m in zip(ids, target, meta))
    stats = {str(k): Counter() for k in (1, 2, 3, 4, "all", "standard", "stress")}
    with Pool(workers, initializer=audit.setup) as procs:
        for n, test, c in procs.imap_unordered(compare, tasks, chunksize=6):
            for label in (str(n), test, "all"):
                stats[label].update(c)
    return stats


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("record", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("--predictions", type=Path)
    parser.add_argument("--workers", type=int, default=4)
    args = parser.parse_args()
    print(json.dumps(report(args.record, args.manifest, args.predictions, args.workers), indent=2))
