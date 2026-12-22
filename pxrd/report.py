"""Summarize unmodified scorer output and extra diagnostics after inference."""

import csv
import json
from collections import Counter
from pathlib import Path

METHODS = ("pursuit", "xdec", "xdec05", "phase", "combined", "dara")


def read(path):
    return json.loads(Path(path).read_text())


def check(targets, submission, result):
    assert set(result["samples"]) == set(targets) >= set(submission)
    assert len(targets) == result["total"] == 2000
    assert result["correct"] == sum(result["samples"].values())
    for k in range(1, 5):
        subset = [sid for sid, row in targets.items() if len(row) == k]
        official = result["by_phase_count"][str(k)]
        assert len(subset) == official["total"]
        assert sum(result["samples"][sid] for sid in subset) == official["correct"]
    for sid, paths in submission.items():
        assert 1 <= len(paths) <= 4 and len(paths) == len(set(paths))
        if result["samples"][sid]:
            assert len(targets[sid]) == len(paths)


def diagnostics():
    fits = dict(map(json.loads, Path("refinements.jsonl").read_text().splitlines()))
    proposals = read("proposals.json")
    assert set(fits) == set(proposals)
    assert all(len(row) == len(proposals[sid]) for sid, row in fits.items())
    status = {sid: any("rwp" in f for f in row) for sid, row in fits.items()}
    categories = Counter(
        f.get("error", "valid").split(":")[0] for row in fits.values() for f in row
    )
    print("Dara fits", dict(categories), "samples", dict(Counter(status.values())))
    return status


def report():
    targets = read("pxrd-challenge/reference/target.json")
    status = diagnostics()
    with open("comparison.csv", "w", newline="") as f, open("counts.csv", "w", newline="") as g:
        table = csv.writer(f)
        table.writerow(
            [
                "method",
                "group",
                "total",
                "submitted",
                "correct",
                "accuracy_pct",
                "count_correct",
                "count_accuracy_pct",
            ]
        )
        counts = csv.writer(g)
        counts.writerow(["method", "true_count", "missing", "pred_1", "pred_2", "pred_3", "pred_4"])
        for name in METHODS:
            result = read(name + "-results.json")
            sub = read(f"runs/{name}/predictions.json")
            check(targets, sub, result)
            groups = {str(n): [s for s, v in targets.items() if len(v) == n] for n in range(1, 5)}
            groups["all"] = list(targets)
            if name == "dara":
                groups["fit"] = [s for s, ok in status.items() if ok]
                groups["fallback"] = [s for s, ok in status.items() if not ok]
                raw = read("runs/pursuit/predictions.json")
                assert all(sub[s] == raw[s] for s in groups["fallback"])
                print("Dara changed", sum(set(raw[s]) != set(sub[s]) for s in sub))
                before = read("pursuit-results.json")["samples"]
                after = result["samples"]
                lost = Counter(
                    (len(raw[s]), len(sub[s])) for s in sub if before[s] and not after[s]
                )
                gained = Counter(
                    (len(raw[s]), len(sub[s])) for s in sub if not before[s] and after[s]
                )
                print("Dara lost by predicted counts", dict(lost), "gained", dict(gained))
            for group, keys in groups.items():
                if not keys:
                    continue
                total = len(keys)
                correct = sum(result["samples"][s] for s in keys)
                cnt = sum(len(sub.get(s, [])) == len(targets[s]) for s in keys)
                sizes = Counter(len(sub.get(s, [])) for s in keys)
                table.writerow(
                    [
                        name,
                        group,
                        total,
                        total - sizes[0],
                        correct,
                        f"{100 * correct / total:.4f}",
                        cnt,
                        f"{100 * cnt / total:.4f}",
                    ]
                )
                if group.isdigit():
                    counts.writerow([name, group, *[sizes[n] for n in range(5)]])
            print(name, result["correct"], "/", result["total"])


if __name__ == "__main__":
    report()
