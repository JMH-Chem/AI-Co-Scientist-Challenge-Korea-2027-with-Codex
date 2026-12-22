"""Validation-only cumulative ceilings. Count each alias at its earliest source."""

import argparse
import csv
import sys
from collections import Counter
from multiprocessing import Pool

import numpy as np

from pxrd.coverage import distinct_match
from pxrd.expand import audit
from pxrd.expand.merge import ORDER
from pxrd.library import connect, expanded
from pxrd.report import read

STAGES = ("mp500", "mp", "alex", "oqmd", "aflow", "jarvis", "wbm")


def stage(source):
    if source.startswith(("alex", "pbe")):
        source = "alex"
    if source == "mp23":
        source = "mp"
    return STAGES.index(source)


def membership():
    """The frozen union has contiguous IDs within each input file."""
    db = connect()
    stats = read("source_stats.json")
    (n,) = db.execute("select count(*) from systems").fetchone()
    result = np.full(n + 1, len(STAGES), dtype="u1")
    offset = 1
    for src in ORDER:
        end = offset + stats[src]["kept"]
        result[offset:end] = stage(src)
        offset = end
    assert offset == n + 1
    for key, src in db.execute("select id,source from aliases"):
        result[key] = min(result[key], stage(src))
    db.close()
    return result


def init(order):
    global priority
    priority = order
    audit.setup()


def evaluate(item):
    sid, paths = item
    groups, _, checks = audit.find_matches(paths, priority)
    stats = []
    for i in range(len(STAGES)):
        choices = [[k for k in row if priority[k] <= i] for row in groups]
        stats.append(
            Counter(
                total=1,
                phases=len(paths),
                structure=int(distinct_match(choices)),
                present_phases=sum(map(bool, choices)),
            )
        )
    return sid, len(paths), stats, checks


def calculate(workers):
    if not expanded():
        raise FileNotFoundError("expanded.db")
    rows = read(audit.ROOT / "target.json")
    groups = [{k: Counter() for k in range(1, 5)} for _ in STAGES]
    covered = set()
    checks = 0
    order = membership()
    with Pool(workers, initializer=init, initargs=(order,)) as pool:
        results = pool.imap_unordered(evaluate, rows.items(), chunksize=4)
        for j, (sid, k, stages, attempts) in enumerate(results, 1):
            checks += attempts
            for stage_counts, stat in zip(groups, stages):
                stage_counts[k].update(stat)
            if stages[-1]["structure"]:
                covered.add(sid)
            if j % 100 == 0:
                print(j, checks, file=sys.stderr, flush=True)
    with open("progressive.csv", "w", newline="") as out:
        wr = csv.writer(out)
        wr.writerow(
            [
                "added_source",
                "candidates",
                "phases",
                "total",
                "structure",
                "pct",
                "present_phases",
                "phase_total",
            ]
        )
        for i, (src, group) in enumerate(zip(STAGES, groups)):
            size = int(np.count_nonzero(order <= i))
            for k, stats in [*group.items(), ("all", sum(group.values(), Counter()))]:
                wr.writerow(
                    [
                        src,
                        size,
                        k,
                        stats["total"],
                        stats["structure"],
                        f"{100 * stats['structure'] / stats['total']:.4f}",
                        stats["present_phases"],
                        stats["phases"],
                    ]
                )
    return rows, covered


def errors(targets, covered):
    from pxrd.report import METHODS

    with open("errors.csv", "w", newline="") as out:
        wr = csv.writer(out)
        wr.writerow(
            [
                "method",
                "phases",
                "total",
                "outside_db",
                "wrong_count_in_db",
                "wrong_structure_in_db",
                "correct",
            ]
        )
        for method in METHODS:
            pred = read(f"runs/{method}/predictions.json")
            result = read(f"{method}-results.json")["samples"]
            assert {s for s, v in result.items() if v}.issubset(covered)
            for k in [1, 2, 3, 4, "all"]:
                ids = {s for s, p in targets.items() if k == "all" or len(p) == k}
                rest = ids & covered
                count_ok = {s for s in rest if len(pred.get(s, [])) == len(targets[s])}
                correct = sum(result[s] for s in ids)
                wr.writerow(
                    [
                        method,
                        k,
                        len(ids),
                        len(ids - rest),
                        len(rest - count_ok),
                        len(count_ok) - correct,
                        correct,
                    ]
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=2)
    errors(*calculate(p.parse_args().workers))
