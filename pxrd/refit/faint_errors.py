"""First failure, measured only on the independent weak-mixture simulator."""

import argparse
import json
from collections import Counter, defaultdict
from pathlib import Path

from pxrd.expand import audit
from pxrd.refit.evaluate import equivalent, formula, records
from pxrd.refit.faint import SIZE


def analyze(root, part):
    target = json.loads((root / (part + ".json")).read_text())
    meta = json.loads((root / (part + "-meta.json")).read_text())
    folder = root / (part + "-run")
    ids = [f"{part}-{n:05d}" for n in range(SIZE)]
    log = records(folder / "f.jsonl", ids)
    picks = records(folder / "f-pred.jsonl", ids)
    audit.setup()
    results = defaultdict(Counter)
    for sid, observed, truth in zip(ids, meta, target, strict=True):
        k = len(truth)
        predicted = tuple(picks[sid]["contrast_wls"])
        match = equivalent(truth)
        if match(predicted):
            category = "correct"
        elif len(predicted) != k:
            category = "count"
        elif any(match(tuple(r)) for r in log[sid]["shortlist"][k - 1]):
            category = "rank"
        else:
            category = "search"
        stats = results[category]
        stats.update(
            total=1,
            one_new_id=int(len(set(predicted) - set(truth)) == 1),
            ratio_error=int(sorted(map(formula, truth)) != sorted(map(formula, predicted))),
            below_003=int(min(observed["height"]) < 0.03),
            up_to_002=int(min(observed["height"]) <= 0.02),
            voigt=int(observed["voigt"]),
        )
    return results


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("part", choices=("tune", "test"))
    a = p.parse_args()
    print(json.dumps(analyze(a.root, a.part), indent=2))
