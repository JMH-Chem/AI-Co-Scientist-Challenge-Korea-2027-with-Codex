"""Check framework-level recovery on the locked one-hidden synthetic tuning split."""

import hashlib
import json
from collections import Counter
from pathlib import Path

from pymatgen.analysis.structure_matcher import FrameworkComparator, StructureMatcher
from pymatgen.core import Structure

from pxrd.expand import audit
from pxrd.prototypes.parent_coverage import FROZEN
from pxrd.refit.evaluate import equivalent, records
from pxrd.refit.withhold import omit


def classify(atom, trial, matcher, framework):
    if matcher.fit(atom, trial):
        return Counter(correct=1)
    if not framework.fit(atom, trial):
        return Counter()
    return Counter(framework=1, anonymous=int(matcher.fit_anonymous(atom, trial)))


def main():
    for name, expected in FROZEN.items():
        if hashlib.sha256(Path(name).read_bytes()).hexdigest() != expected:
            raise ValueError("expected the frozen synthetic tuning split")
    audit.setup()
    truth = json.loads(Path("split/tune.json").read_bytes())
    ids = [f"tune-{i:05}" for i in range(len(truth))]
    choices = records(Path("window-tune-miss/final.jsonl"), ids)
    framework = StructureMatcher(comparator=FrameworkComparator(), ltol=0.2, stol=0.3, angle_tol=5)
    stats = Counter()
    for sid, target, hidden in zip(ids, truth, omit(truth), strict=True):
        model = choices[sid]["model"]
        if not model:
            continue
        if hidden in model["parents"] or hidden not in target:
            raise ValueError("omission mismatch")
        stats["generated"] += 1
        remaining = [row for row in target if row != hidden]
        if len(remaining) != len(model["parents"]):
            continue
        stats["depth"] += 1
        if remaining and not equivalent(remaining)(tuple(model["parents"])):
            continue
        stats["parents"] += 1
        atom = audit.parse(hidden + 1)
        trial = Structure.from_str(model["cif"], fmt="cif")
        stats.update(classify(atom, trial, audit.matcher, framework))
    print(json.dumps(stats, sort_keys=True))


if __name__ == "__main__":
    main()
