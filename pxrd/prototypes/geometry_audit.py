"""Aggregate the available element support on the one-hidden tuning set."""

import json
from collections import Counter
from contextlib import closing
from pathlib import Path

from pymatgen.symmetry.analyzer import SpacegroupAnalyzer

from pxrd.library import connect, get_structure
from pxrd.prototypes.parent_coverage import FROZEN
from pxrd.prototypes.reconsider import inadequate
from pxrd.refit.evaluate import records
from pxrd.refit.lineup import digest
from pxrd.refit.withhold import omit

TRUTH = "split/tune.json"
PREDICTION = "reindex-tune-miss/final.jsonl"
PINNED = {
    TRUTH: FROZEN[TRUTH],
    PREDICTION: "f51abda4ecb1270551cc931314072bc1bef34ff8f941b85ae814a70b41fac89d",
}


def count(cases, decisions, hidden, db):
    reach = Counter()
    symmetry = Counter()
    for target, choice, missing in zip(cases, decisions, hidden, strict=True):
        if not inadequate(choice):
            continue
        model = choice["model"]
        if missing not in target or missing in model["parents"]:
            raise ValueError("unexpected missing phase")
        reach["high"] += 1
        if sorted(model["parents"]) != sorted(set(target) - {missing}):
            continue
        reach["parents"] += 1
        atom = get_structure(db, missing + 1)
        if set(atom.symbol_set) != set(model["elements"]):
            continue
        reach["support"] += 1
        group = SpacegroupAnalyzer(atom, symprec=0.1, angle_tolerance=5).get_crystal_system()
        symmetry[group] += 1
    return dict(totals=reach, symmetry=symmetry)


if __name__ == "__main__":
    if any(digest(Path(name)) != pin for name, pin in PINNED.items()):
        raise ValueError("expected the original synthetic tuning draw and REINDEX")
    truth = json.loads(Path(TRUTH).read_bytes())
    ids = [f"tune-{i:05}" for i in range(len(truth))]
    predictions = records(Path(PREDICTION), ids)
    with closing(connect()) as connection:
        report = count(truth, (predictions[k] for k in ids), omit(truth), connection)
    print(json.dumps(report, sort_keys=True))
