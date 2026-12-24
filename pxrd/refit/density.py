"""Correct a bounded near-tie score using the other unlabeled observations.

Estimate the ratio of the (source family, unit-cell size) density of predicted
phases to that of the candidate catalogue. Never include the observation
being ranked in the estimated count. Only the original FB choices contribute,
so the correction cannot reinforce itself through successive iterations.
"""

import argparse
import json
import math
from collections import Counter
from functools import lru_cache
from pathlib import Path

from pxrd.library import connect
from pxrd.refit.choice import select
from pxrd.refit.select import read


def source_group(source):
    if source.startswith("mp"):
        return "mp"
    if source.startswith(("aflow", "nomad")):
        return "aflow"
    if source.startswith("oqmd"):
        return "oqmd"
    if source.startswith("pbe"):
        return "alex_more"
    if source.startswith("alex") and source[4:].isdigit():
        return "alex"
    return "additional"


def category(source, n):
    if n < 1:
        raise ValueError("positive cell size required")
    return source_group(source), min(7, (n - 1).bit_length())


def inventory(db):
    rows = Counter(db.execute("select source, length(numbers)/4 from systems"))
    population = Counter()
    for (source, n), count in rows.items():
        population[category(source, n)] += count
    return population


def adjustment(sample, population):
    """Log count ratio with four pseudo-observations per cell and a bounded effect."""
    total = sample.total()
    size = population.total()
    if size <= 0 or any(n < 0 for n in sample.values()) or set(sample).difference(population):
        raise ValueError("inconsistent population counts")
    return {
        key: min(1.5, max(-1.5, 0.75 * math.log((sample[key] + 4) / (total * (count / size) + 4))))
        for key, count in population.items()
    }


def predict(records, group, population):
    # Rows are retrieval keys only. Self-exclusion removes all phases, even
    # when two members of a mixture occupy the same histogram cell.
    baseline = Counter()
    for rec in records.values():
        if select(rec) != rec["balanced"]:
            raise ValueError("FB baseline mismatch")
        baseline.update(map(group, rec["balanced"]))
    for name, rec in records.items():
        previous = rec["balanced"]
        options = rec["groups"]
        best = previous
        if len(options) > 1:
            sample = baseline.copy()
            sample.subtract(map(group, previous))
            bias = adjustment(sample, population)
            score = []
            for cost, rows in zip(rec["base"], options, strict=True):
                if len(rows) != len(previous):
                    raise ValueError("different phase count")
                score.append(cost + sum(bias[group(row)] for row in rows))
            best = select(dict(rec, base=score))
        yield name, dict(original=rec["original"], balanced=previous, density=best)


def main(data, output):
    records = read(data)
    db = connect()

    @lru_cache(maxsize=None)
    def group(row):
        hit = db.execute(
            "select source, length(numbers)/4 from systems where id=?", (row + 1,)
        ).fetchone()
        if hit is None:
            raise ValueError("missing public row")
        return category(*hit)

    try:
        population = inventory(db)
        changed = 0
        with output.open("x") as f:
            for name, item in predict(records, group, population):
                changed += item["density"] != item["balanced"]
                print(json.dumps([name, item], allow_nan=False, separators=(",", ":")), file=f)
        print(
            "catalogue",
            population.total(),
            "observations",
            len(records),
            "changed",
            changed,
            flush=True,
        )
    finally:
        db.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("features", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    main(a.features, a.output)
