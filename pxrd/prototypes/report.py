"""Paired post-scoring reports, including predictions with newly indexed phases.

Read only the official outcome flags, reference phase counts and submitted paths.
Do not export per-sample errors or feed the reports back into prediction.
"""

import argparse
import json
from collections import Counter
from pathlib import Path

from scipy.stats import binomtest

from pxrd.report import read


def validate(counts, submitted, score):
    status = score["samples"]
    if counts.keys() != submitted.keys() or counts.keys() != status.keys():
        raise ValueError("different samples in official score and submission")
    if any(not isinstance(v, bool) for v in status.values()):
        raise ValueError("invalid score type")
    if score["total"] != len(status) or score["correct"] != sum(status.values()):
        raise ValueError("invalid overall total")
    for sid, k in counts.items():
        row = submitted[sid]
        if k not in (1, 2, 3, 4) or not 1 <= len(row) <= 4 or len(set(row)) != len(row):
            raise ValueError("invalid phase count or repeated file")
        if status[sid] and len(row) != k:
            raise ValueError("incorrect phase count marked correct")
    for k in (1, 2, 3, 4):
        truth = [status[i] for i in counts if counts[i] == k]
        group = score["by_phase_count"][str(k)]
        if (len(truth), sum(truth)) != (group["total"], group["correct"]):
            raise ValueError("invalid stratified score")


def summary(counts, submissions, scores):
    if len(submissions) < 2 or scores.keys() != submissions.keys() or not counts:
        raise ValueError("expected paired submissions")
    result = {}
    for name, predictions in submissions.items():
        validate(counts, predictions, scores[name])
        stats = {str(k): Counter() for k in (1, 2, 3, 4, "all")}
        for sid, paths in predictions.items():
            ok = scores[name]["samples"][sid]
            indexed = any(Path(path).name.startswith("indexed_") for path in paths)
            k = counts[sid]
            s = Counter(
                total=1,
                correct=int(ok),
                under=int(len(paths) < k),
                over=int(len(paths) > k),
                wrong_structure=int(not ok and len(paths) == k),
                indexed=int(indexed),
                indexed_ok=int(indexed and ok),
            )
            for other, info in scores.items():
                if other == name:
                    continue
                before = info["samples"][sid]
                s["gain_" + other] = int(ok and not before)
                s["loss_" + other] = int(before and not ok)
                s["indexed_gain_" + other] = int(indexed and ok and not before)
                s["indexed_loss_" + other] = int(indexed and before and not ok)
            stats[str(k)].update(s)
            stats["all"].update(s)
        total = stats["all"]
        for other in submissions:
            if other != name:
                good, bad = total["gain_" + other], total["loss_" + other]
                if good - bad != total["correct"] - scores[other]["correct"]:
                    raise ValueError("inconsistent paired scores")
                total["p_" + other] = (
                    float(binomtest(good, good + bad).pvalue) if good + bad else 1.0
                )
        result[name] = stats
    return result


def main(args):
    counts = {sid: len(paths) for sid, paths in read(args.reference / "target.json").items()}
    submissions, scores = {}, {}
    for name, folder, tag in args.arm:
        if name in submissions:
            raise ValueError("duplicate arm label")
        submissions[name] = read(Path(folder) / "runs" / tag / "predictions.json")
        scores[name] = read(Path(folder) / f"{tag}-results.json")
    print(json.dumps(summary(counts, submissions, scores), indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument(
        "--arm", nargs=3, action="append", required=True, metavar=("NAME", "ROOT", "TAG")
    )
    main(parser.parse_args())
