"""Cumulative coverage after scoring, in the actual order of appended sources.

Only counts are emitted. A duplicate label cannot improve coverage because the
corresponding representative has an equal or smaller index.
"""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.coverage import distinct_match
from pxrd.expand import audit
from pxrd.library import connect


def boundaries(sources, starts, n):
    if not starts or len(set(starts)) != len(starts):
        raise ValueError("a non-empty list of distinct stages is required")
    offsets = {}
    total = 0
    for source, info in sources.items():
        total += info.get("kept", 0)
        if source in starts:
            offsets[source] = total
    if total != n or list(offsets) != starts or offsets[starts[-1]] != n:
        raise ValueError("provide chronological source cutoffs through the final source")
    # Database IDs are 1-based and the boundary itself belongs to the prefix.
    bounds = list(offsets.values())
    order = np.searchsorted(bounds, np.arange(n + 1), side="left")
    return offsets, order.astype(np.int32)


def init(directory, ranks, count):
    global priority, stages
    priority, stages = ranks, count
    audit.ROOT = directory
    audit.setup()


def aggregate(groups, ranks, count):
    stats = []
    for i in range(count):
        allowed = [[k for k in row if ranks[k] <= i] for row in groups]
        stats.append(
            Counter(
                total=1,
                phases=len(groups),
                structure=int(distinct_match(allowed)),
                present_phases=sum(map(bool, allowed)),
            )
        )
    return stats


def one(files):
    groups, chem, _ = audit.find_matches(files, priority)
    totals = aggregate(groups, priority, stages)
    totals[-1]["composition"] = int(all(chem))
    return len(files), totals


def report(reference, stages, workers):
    labels = json.loads((reference / "target.json").read_bytes())
    source_stats = json.loads(Path("source_stats.json").read_bytes())
    db = connect()
    n = db.execute("select count(*) from systems").fetchone()[0]
    db.close()
    offsets, ranks = boundaries(source_stats, stages, n)
    results = {s: {str(k): Counter() for k in [1, 2, 3, 4, "all"]} for s in stages}
    with Pool(workers, initializer=init, initargs=(reference, ranks, len(stages))) as procs:
        for k, row in procs.imap_unordered(one, labels.values(), chunksize=5):
            for name, value in zip(stages, row):
                results[name][str(k)].update(value)
                results[name]["all"].update(value)
    return {"cumulative_rows": offsets, "coverage": results}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("stages", nargs="+")
    p.add_argument("--workers", type=int, default=2)
    options = p.parse_args()
    print(json.dumps(report(options.reference, options.stages, options.workers), indent=2))
