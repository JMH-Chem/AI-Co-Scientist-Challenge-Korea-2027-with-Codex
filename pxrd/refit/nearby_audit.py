"""Post-scoring diagnostic of the remaining headroom in FB near ties.

Requires a frozen prediction-only table and both official score files. Never
saves individual decisions, reference matches or the identity of any row.
"""

import argparse
import json
from collections import Counter
from pathlib import Path

from pxrd.expand import audit
from pxrd.prototypes.report import validate
from pxrd.refit.choice import select
from pxrd.refit.lineup import digest
from pxrd.refit.report import read
from pxrd.refit.select import read as records
from pxrd.search.audit import row_matcher
from pxrd.search.retry import keys

CATEGORIES = ("generated", "singleton", "all_compatible", "outside", "reachable")


def active(item, generated):
    groups = item["groups"]
    if generated:
        return "generated"
    if len(groups) == 1:
        return "singleton"
    if all(len(row) == len(groups) for row in item["peers"]):
        return "all_compatible"
    return None


def diagnosis(item, shortlist, generated, match):
    """Partition retained same-depth errors by the earliest remaining limit."""
    if item["balanced"] != select(item) or any(g not in shortlist for g in item["groups"]):
        raise ValueError("inconsistent candidate table")
    if match(item["balanced"]):
        raise ValueError("expected an incorrectly classified public prediction")
    if not any(map(match, shortlist)):
        return None
    limit = active(item, generated)
    if limit:
        return limit
    return "reachable" if any(map(match, item["groups"])) else "outside"


def assess(target, log, item, baseline, new, previous_ok, current_ok):
    group = list(keys(baseline))
    if (
        item["balanced"] != group
        or item["original"] != log["levels"][len(group) - 1]["rows"]
        or select(item) != group
    ):
        raise ValueError("FB submission does not match the frozen candidates")
    indexed = any(Path(p).name.startswith("indexed_") for p in new)
    if not indexed and (baseline != new or previous_ok != current_ok):
        raise ValueError("unexpected public change")
    if previous_ok and not current_ok:
        raise ValueError("audit restricted to WINDOW comparisons without replacement losses")
    eligible = active(item, indexed) is None
    out = Counter(
        total=1,
        correct=int(current_ok),
        eligible=int(eligible),
        eligible_errors=int(eligible and not current_ok),
    )
    k = len(target)
    if current_ok or len(group) != k:
        return out
    match = row_matcher(target)
    key = diagnosis(
        item,
        log["shortlist"][k - 1],
        indexed,
        lambda values: match(tuple(v + 1 for v in values)),
    )
    if key:
        out["rank"] += 1
        out[key] += 1
    return out


def verify(bank, expected):
    folder = Path("nearby-" + bank)
    manifest = folder / "frozen.sha256"
    if digest(manifest) != expected:
        raise ValueError("input-only manifest changed")
    needed = {f"runs/{bank}{stage}.sha256" for stage in ("f", "fb", "window")}
    needed.update(
        {
            f"f-{bank}.jsonl",
            f"f-{bank}-pred.jsonl",
            f"balance-{bank}.jsonl",
            f"window-{bank}/final.jsonl",
            "../precision/frequency.json",
            str(folder / "features.jsonl"),
        }
    )
    for line in manifest.read_text().splitlines():
        code, path = line.split("  ", 1)
        if path not in needed or digest(Path(path)) != code:
            raise ValueError("input-only table or source changed")
        needed.remove(path)
    if needed:
        raise ValueError("incomplete freeze")
    return records(folder / "features.jsonl")


def report(args):
    bank = args.bank
    features = verify(bank, args.frozen)
    logs = records(Path(f"f-{bank}.jsonl"))
    if logs.keys() != features.keys():
        raise ValueError("candidate observation mismatch")
    submitted, scores = [], []
    for suffix, expected in (("fb_balanced", args.fb), ("window", args.window)):
        name = bank + suffix
        path = Path(name + "-results.json")
        if digest(path) != expected:
            raise ValueError("unexpected official score hash")
        scores.append(read(path))
        submitted.append(read(Path("runs") / name / "predictions.json"))
    audit.ROOT = args.reference
    truth = read(args.reference / "target.json")
    if truth.keys() != features.keys() or len(truth) != 2000:
        raise ValueError("inconsistent development inputs")
    counts = {key: len(v) for key, v in truth.items()}
    for submission, score in zip(submitted, scores, strict=True):
        validate(counts, submission, score)
    audit.setup()
    result = {str(k): Counter() for k in (1, 2, 3, 4, "all")}
    for key, paths in truth.items():
        changes = assess(
            paths,
            logs[key],
            features[key],
            *(d[key] for d in submitted),
            *(s["samples"][key] for s in scores),
        )
        result["all"].update(changes)
        result[str(counts[key])].update(changes)
    for row in result.values():
        if row["rank"] != sum(row[name] for name in CATEGORIES):
            raise ValueError("overlapping diagnoses")
        if row["reachable"] > row["eligible_errors"]:
            raise ValueError("ineligible match")
    if result["all"]["rank"] != {"n": 33, "j": 34}[bank]:
        raise ValueError("earlier rank diagnosis not reproduced")
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("bank", choices=("j", "n"))
    p.add_argument("reference", type=Path)
    for name in ("frozen", "fb", "window"):
        p.add_argument("--" + name, required=True)
    print(json.dumps(report(p.parse_args()), indent=2))
