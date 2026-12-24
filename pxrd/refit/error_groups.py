"""Aggregate post-scoring analysis of a frozen public selection and an indexed variant.

Report separate marginal counts for each failure category. No per-input
scores, row numbers, file names, formulas or fitted structures are emitted.
The feature summaries describe the original public fit before re-ranking.
"""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

from pymatgen.core import Structure

from pxrd.coverage import distinct_match
from pxrd.expand import audit
from pxrd.expand.merge import reduced
from pxrd.prototypes.outcome import CATEGORIES
from pxrd.prototypes.report import validate
from pxrd.refit.select import read as logs
from pxrd.report import read
from pxrd.search.audit import formula, row_matcher
from pxrd.search.retry import keys


def quality(record, level):
    """Reference-free attributes computed before public or indexed substitution."""
    excess = level["dev"] / 8501
    height = level["height"]
    return Counter(
        total=1,
        single=int(len(level["rows"]) == 1),
        changed_cell=int("metric_row" in level or "shifted" in level),
        weak=int(min(level["drop"]) < 300),
        height_low=int(sum(height) > 0 and min(height) < 0.05 * sum(height)),
        decent=int(0.90 <= excess <= 1.08),
        poor=int(excess > 1.25),
        sparse_counts=int(record["counts"] < 200),
        contrast=int("contrast" in record),
    )


def diagnose(data):
    target, record, selected, public_ok, final_ok, indexed = data
    k = len(target)
    before = keys(selected)
    row = quality(record, record["levels"][len(before) - 1])
    row.update(
        indexed=int(indexed),
        changed_count=int(len(before) != k),
        mixture=int(k > 1),
    )
    if final_ok:
        return "correct", row
    if public_ok:
        if not indexed:
            raise ValueError("unexpected replacement loss")
        return "replacement_loss", row
    truth = sorted(
        reduced(tuple(Structure.from_file(audit.ROOT / path).atomic_numbers)) for path in target
    )
    ratio = sorted(formula(r + 1) for r in before)
    row.update(same_ratios=int(truth == ratio))
    keep = record["shortlist"][k - 1] if k <= len(record["shortlist"]) else []
    matches = row_matcher(target)
    if len(before) == k and matches([r + 1 for r in before]):
        raise ValueError("mismatch against official public outcome")
    retained = [candidate for candidate in keep if matches([r + 1 for r in candidate])]
    if retained:
        if len(before) != k:
            return "count", row
        other = min(len(set(before) - set(g)) for g in retained)
        row.update(one_row_away=int(other == 1))
        return "rank", row
    groups, chem, _ = audit.find_matches(target)
    if distinct_match(groups):
        return "lost", row
    empty = sum(not hits for hits in groups)
    row.update(
        possible_ratios=int(all(chem)),
        one_unavailable=int(empty == 1),
        multiple_unavailable=int(empty > 1),
        conflict=int(empty == 0),
    )
    return "absent", row


def cases(target, records, submitted, flags, after, status):
    if records.keys() != target.keys():
        raise ValueError("incomplete search log")
    for sid, paths in target.items():
        before, final = submitted[sid], after[sid]
        indexed = any(Path(path).name.startswith("indexed_") for path in final)
        if not indexed and (before != final or flags[sid] != status[sid]):
            raise ValueError("unrelated changes outside indexed proposals")
        record = records[sid]
        public = keys(before)
        if list(public) not in record["shortlist"][len(public) - 1]:
            raise ValueError("public prediction not retained")
        yield paths, record, before, flags[sid], status[sid], indexed


def reconcile(stats, expected):
    for key in (*CATEGORIES, "replacement_loss"):
        if expected.get(key, 0) != stats[key]["total"]:
            raise ValueError("disagreement with original aggregate analysis")
    absent = stats["absent"]
    if absent["total"] != sum(
        absent[k] for k in ("one_unavailable", "multiple_unavailable", "conflict")
    ):
        raise ValueError("unreconciled catalogue errors")


def report(args):
    audit.ROOT = args.reference
    target = read(args.reference / "target.json")
    counts = {sid: len(t) for sid, t in target.items()}
    frozen = []
    for name in (args.before, args.after):
        submission = read(Path("runs") / name / "predictions.json")
        score = read(Path(name + "-results.json"))
        validate(counts, submission, score)
        frozen.extend((submission, score["samples"]))
    stats = {key: Counter() for key in (*CATEGORIES, "replacement_loss")}
    tasks = cases(target, logs(args.fits), *frozen)
    with Pool(args.workers, initializer=audit.setup) as pool:
        for label, measurements in pool.imap_unordered(diagnose, tasks, chunksize=10):
            stats[label].update(measurements)
    reconcile(stats, read(args.breakdown)["all"])
    return stats


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("reference", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("before")
    p.add_argument("after")
    p.add_argument("breakdown", type=Path)
    p.add_argument("--workers", type=int, default=1)
    print(json.dumps(report(p.parse_args()), indent=2))
