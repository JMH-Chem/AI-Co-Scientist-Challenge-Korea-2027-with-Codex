"""After scoring only, check whether the retained beams contained the right combination."""

import json
import os
from collections import Counter
from functools import lru_cache
from multiprocessing import Pool

from pymatgen.core import Structure

from pxrd.coverage import distinct_match
from pxrd.expand import audit
from pxrd.expand.merge import reduced
from pxrd.report import read


@lru_cache(maxsize=8192)
def formula(key):
    return audit.db.execute("select formula from systems where id=?", (key,)).fetchone()[0]


def row_matcher(paths):
    """One memoized, one-to-one structure test per validation pattern."""
    refs = [Structure.from_file(audit.ROOT / path) for path in paths]
    ratios = [reduced(tuple(r.atomic_numbers)) for r in refs]

    @lru_cache(maxsize=None)
    def hit(i, key):
        if formula(key) != ratios[i]:
            return False
        try:
            return audit.matcher.fit(refs[i], audit.parse(key))
        except (ValueError, ArithmeticError, RuntimeError):
            return False

    def works(row):
        if sorted(map(formula, row)) != sorted(ratios):
            return False
        return distinct_match([[key for key in row if hit(i, key)] for i in range(len(refs))])

    return works


def evaluate(item):
    paths, rows, correct_count, auto_hit, physics_hit = item
    works = row_matcher(paths)
    first = works(rows[0])
    available = first or any(works(row) for row in rows[1:])
    assert auto_hit == (correct_count and first)
    assert not physics_hit or (correct_count and available)
    return len(paths), Counter(
        total=1,
        first=int(first),
        available=int(available),
        count_loss=int(available and not correct_count),
        rank_loss=int(available and correct_count and not physics_hit),
        correct=int(physics_hit),
    )


def main():
    target = read(audit.ROOT / "target.json")
    pred = read("runs/auto/predictions.json")
    auto = read("auto-results.json")["samples"]
    final = read("physics-results.json")["samples"]
    totals = {k: Counter() for k in range(1, 5)}
    inputs = []
    with open("beam.jsonl") as f:
        for line in f:
            sid, depths = json.loads(line)
            paths = target[sid]
            k = len(paths)
            # Vanishing supports may stop expansion before depth four.
            rows = [[r + 1 for r in a[0]] for a in depths[k - 1]] if k <= len(depths) else [[]]
            inputs.append((paths, rows, len(pred[sid]) == k, auto[sid], final[sid]))
    assert len(inputs) == len(target)
    with Pool(int(os.environ.get("JOBS", "4")), initializer=audit.setup) as pool:
        for k, c in pool.imap_unordered(evaluate, inputs, chunksize=4):
            totals[k].update(c)
    totals["all"] = sum(totals.values(), Counter())
    print(json.dumps(totals, indent=2))


if __name__ == "__main__":
    main()
