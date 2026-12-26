"""Aggregate, post hoc prioritization of already-frozen FB-based submissions.

Construct the groups from the input-only public fit and prediction before
reading an official result. Never emit a per-case assignment, row or formula.
The grouping must not change the submitted phase count or crystal structures.
"""

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path

from pxrd.prototypes.report import validate
from pxrd.refit.lineup import check, digest
from pxrd.refit.report import GROUP_NAMES, GROUPS, TOTAL, read, score, unique

VARIANTS = (
    "window",
    "reconsider",
    "protected",
    "adequate",
    "joint",
    "ortho",
    "diverse",
    "reindex",
    "variants",
    "residual",
    "marginal",
    "mono",
    "ablation",
    "fourier",
    "root",
    "fisher",
    "overlap",
    "centering",
    "prefit",
    "shared",
    "wyckoff",
    "partitions",
    "bands",
    "tilt",
    "replace",
    "ensemble",
    "symprec",
    "contact",
    "fine",
    "branches",
    "routed",
    "excess",
    "inclined",
    "combined",
    "edit",
)


def records(path):
    data = {}
    with path.open() as stream:
        for line in stream:
            name, row = json.loads(line, object_pairs_hook=unique)
            if name in data:
                raise ValueError("duplicate input")
            data[name] = row
    return data


def category(log, choices, submission):
    before = choices["original"]
    public = choices["balanced"]
    count = len(before)
    if not (1 <= count <= 4 and len(public) == count == len(choices["f"])):
        raise ValueError("public depth mismatch")
    level = log["levels"][count - 1]
    if level["rows"] != before or len(level["drop"]) != count:
        raise ValueError("public fit mismatch")
    if not all(math.isfinite(v) and v >= 0 for v in [level["dev"], *level["drop"]]):
        raise ValueError("invalid public fit")
    if any(s.startswith("cifs/indexed_") for s in submission):
        return "generated"
    if sorted(submission) != sorted(f"cifs/union_{row + 1}.cif" for row in public):
        raise ValueError("submission does not fall back to FB")
    if (
        "metric_row" in level
        or "shifted" in level
        or level["missing"] > 0
        or level["dev"] / 8501 > 1.25
    ):
        return "difficult_fit"
    if min(level["drop"]) < 300:
        return "weak"
    if sorted(public) != sorted(choices["f"]):
        return "disagreement"
    return "remaining"


def assignments(root, bank, manifest, variant="window"):
    if variant not in VARIANTS:
        raise ValueError("unregistered FB variant")
    tag = bank + variant
    if manifest != check(root, tag, tag):
        raise ValueError("unexpected submission manifest")
    log = Path(f"f-{bank}.jsonl")
    choices = Path(f"balance-{bank}.jsonl")
    pred = Path("runs") / tag / "predictions.json"
    registered = (root / "runs" / (tag + ".sha256")).read_text().splitlines()
    for path in (log, choices, pred):
        if f"{digest(root / path)}  {path}" not in registered:
            raise ValueError("missing review input in submission manifest")
    logs, picks = records(root / log), records(root / choices)
    submitted = read(root / pred)
    if submitted.keys() != logs.keys() or logs.keys() != picks.keys() or len(logs) != TOTAL:
        raise ValueError("different cases")
    groups = {s: category(logs[s], picks[s], files) for s, files in submitted.items()}
    return submitted, groups


def summary(groups, manifest):
    counts = Counter(groups.values())
    if set(counts) - set(GROUP_NAMES):
        raise ValueError("unregistered review group")
    raw = json.dumps(groups, sort_keys=True, separators=(",", ":")).encode()
    return dict(manifest=manifest, groups_sha256=hashlib.sha256(raw).hexdigest(), sizes=counts)


def aggregate(groups, submitted, expected, outcome):
    if groups.keys() != submitted.keys():
        raise ValueError("unmatched review groups")
    validate(expected, submitted, outcome)
    cells = [[0] * 4 for _ in range(4)]
    bins = {name: dict(n=0, errors=0, wrong_count=0) for name in GROUP_NAMES}
    for sid, name in groups.items():
        k, r = expected[sid], len(submitted[sid])
        cells[k - 1][r - 1] += 1
        entry = bins[name]
        entry["n"] += 1
        entry["errors"] += int(not outcome["samples"][sid])
        entry["wrong_count"] += int(k != r)
    return dict(groups=bins, confusion=cells)


def evaluate(root, bank, manifest, reference=None, frozen=None, official=None, variant="window"):
    submitted, groups = assignments(root, bank, manifest, variant)
    result = summary(groups, manifest)
    if reference is None and frozen is None and official is None:
        return result
    if reference is None or frozen != result["groups_sha256"] or not official:
        raise ValueError("use the registered assignments and official result")
    path = root / (bank + variant + "-results.json")
    if digest(path) != official:
        raise ValueError("unregistered grading result")
    outcome = read(path)
    score(outcome)
    truth = {k: len(v) for k, v in read(reference / "target.json").items()}
    if [sum(v == i for v in truth.values()) for i in range(1, 5)] != list(GROUPS):
        raise ValueError("expected the complete development package")
    result.update(aggregate(groups, submitted, truth, outcome))
    result["official_sha256"] = official
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bank", choices=["n", "j", "k", "l", "x", "extended"])
    p.add_argument("manifest")
    p.add_argument("--variant", choices=VARIANTS, default="window")
    p.add_argument("--reference", type=Path)
    p.add_argument("--frozen")
    p.add_argument("--official")
    a = p.parse_args()
    report = evaluate(Path("."), **vars(a))
    print(json.dumps(report, indent=2))
