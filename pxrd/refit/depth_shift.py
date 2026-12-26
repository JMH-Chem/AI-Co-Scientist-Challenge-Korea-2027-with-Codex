"""Audit phase counts before and after J BANDS, using only frozen, graded results.

error_groups.changed_count concerns the FB choice. Recompute first failure
for every mismatch on either side to avoid attributing it to the final answer.
Only aggregates leave this post-score check.
"""

import argparse
import json
from collections import Counter
from pathlib import Path

from pxrd.expand import audit
from pxrd.prototypes.report import validate
from pxrd.refit import error_groups
from pxrd.refit.lineup import check, digest
from pxrd.refit.score_stability import INDEX
from pxrd.refit.select import read as logs
from pxrd.report import read

PUBLIC = "79347a5ad299a77dbd32ffd726e782d82844919040cdcd98a9c570d779dda6de"
BANDS = "235d2882e57accd3963c4735550e1f60db8d96d94a64195232cad7568ed730dd"
FILES = {
    "jfb_balanced-results.json": "28c2a47bf8d106868490858f4a169d56c4b8311169fec1047a30e51090da8c00",
    "jbands-results.json": "358ee5088ac9378e9f96e7d841fad03de05f6bf2db901bcf7f0a9bdecb4b53ed",
    "f-j.jsonl": "833c0ff618144befd35cdedcd681baa9aef1ccd99bae1ce799ac280a8b3806f1",
    "union.sha256": "4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb",
}


def summarize(rows):
    changes = Counter()
    before, after = Counter(), Counter()
    total = 0
    for truth, public, final, label in rows:
        if not all(1 <= k <= 4 for k in (truth, public, final)):
            raise ValueError("impossible phase count")
        total += 1
        if public != truth:
            before[label] += 1
        if final != truth:
            if label == "correct":
                raise ValueError("correct with wrong final count")
            after[label] += 1
        if public != final:
            if public == truth:
                changes["new_mismatch"] += 1
            elif final == truth:
                changes["fixed_count"] += 1
            else:
                changes["still_wrong"] += 1
    if after.total() - before.total() != changes["new_mismatch"] - changes["fixed_count"]:
        raise ValueError("inconsistent counts")
    return dict(samples=total, changes=changes, public_mismatch=before, final_mismatch=after)


def report(reference):
    root = Path.cwd()
    path = reference / "target.json"
    if digest(path) != INDEX or any(digest(root / k) != v for k, v in FILES.items()):
        raise ValueError("unregistered inputs")
    if check(root, "jfb", "jfb_balanced") != PUBLIC or check(root, "jbands", "jbands") != BANDS:
        raise ValueError("unexpected submissions")
    target = read(path)
    counts = {sid: len(t) for sid, t in target.items()}
    frozen = []
    for arm in ("jfb_balanced", "jbands"):
        submission = read(root / "runs" / arm / "predictions.json")
        score = read(root / (arm + "-results.json"))
        validate(counts, submission, score)
        frozen.extend((submission, score["samples"]))
    audit.ROOT = reference
    audit.setup()
    tasks = error_groups.cases(target, logs(root / "f-j.jsonl"), *frozen)

    def rows():
        for (sid, k), task in zip(counts.items(), tasks, strict=True):
            a, b = len(frozen[0][sid]), len(frozen[2][sid])
            label = error_groups.diagnose(task)[0] if a != k or b != k else None
            yield k, a, b, label

    return summarize(rows())


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    args = parser.parse_args()
    print(json.dumps(report(args.reference), indent=2, sort_keys=True))
