"""Paired diagnostics after all four predictions and official scores are frozen."""

import argparse
import csv
from collections import Counter
from pathlib import Path

from pxrd.report import check, read

METHODS = ("pursuit", "beam", "auto", "physics")
COUNTS = ("1", "2", "3", "4")


def compare(base):
    target = read("pxrd-challenge/reference/target.json")
    previous = read(base / "pursuit-results.json")
    assert read("pursuit-results.json") == previous, "wrong baseline"
    ceiling = read(base / "coverage.json")
    retained = read("beam_coverage.json")
    partial = read("stage_partial.json")
    pred = {}
    scores = {}
    for name in METHODS:
        result = read(f"{name}-results.json")
        pred[name] = read(f"runs/{name}/predictions.json")
        assert pred[name].keys() == target.keys()
        check(target, pred[name], result)
        scores[name] = result["samples"]
    for sid in target:
        assert len(pred["beam"][sid]) == len(pred["pursuit"][sid])
        assert len(pred["auto"][sid]) == len(pred["physics"][sid])
        if len(pred["beam"][sid]) == len(pred["auto"][sid]):
            assert pred["beam"][sid] == pred["auto"][sid]
    with (
        open("stage_scores.csv", "w", newline="") as overall,
        open("stage_counts.csv", "w", newline="") as counts,
        open("stage_changes.csv", "w", newline="") as changes,
        open("stage_errors.csv", "w", newline="") as errors,
    ):
        summary = csv.writer(overall)
        confusion = csv.writer(counts)
        pairs = csv.writer(changes)
        failure = csv.writer(errors)
        summary.writerow(
            [
                "method",
                "phases",
                "total",
                "correct",
                "pct",
                "base_delta_pp",
                "previous_delta_pp",
                "count_correct",
                "count_pct",
                "matched_components",
                "actual_components",
                "predicted_components",
            ]
        )
        confusion.writerow(["method", "actual_count", "pred_1", "pred_2", "pred_3", "pred_4"])
        pairs.writerow(
            ["from", "to", "phases", "changed_sets", "gained", "lost", "net", "delta_pp"]
        )
        failure.writerow(
            [
                "phases",
                "total",
                "outside_db",
                "missing_from_beam",
                "wrong_count_in_beam",
                "wrong_rank",
                "correct",
            ]
        )
        for group in [*COUNTS, "all"]:
            ks = COUNTS if group == "all" else (group,)
            ids = [s for s, paths in target.items() if str(len(paths)) in ks]
            n = len(ids)

            def pct(hits, n=n):
                return f"{100 * hits / n:.6f}"

            upper = sum(ceiling[k]["structure"] for k in ks)
            row = retained[group]
            assert row["available"] <= upper <= n and n == row["total"]
            assert row["available"] == row["count_loss"] + row["rank_loss"] + row["correct"]
            assert row["correct"] == sum(scores["physics"][s] for s in ids)
            failure.writerow(
                [
                    group,
                    n,
                    n - upper,
                    upper - row["available"],
                    row["count_loss"],
                    row["rank_loss"],
                    row["correct"],
                ]
            )
            correct = {m: sum(scores[m][s] for s in ids) for m in METHODS}
            for j, method in enumerate(METHODS):
                before = METHODS[max(0, j - 1)]
                cnt = sum(len(pred[method][s]) == len(target[s]) for s in ids)
                profile = Counter(len(pred[method][s]) for s in ids)
                metrics = sum((Counter(partial[method][k]) for k in ks), Counter())
                assert metrics["predicted"] == sum(k * v for k, v in profile.items())
                assert correct[method] <= min(cnt, upper)
                summary.writerow(
                    [
                        method,
                        group,
                        n,
                        correct[method],
                        pct(correct[method]),
                        pct(correct[method] - correct["pursuit"]),
                        pct(correct[method] - correct[before]),
                        cnt,
                        pct(cnt),
                        metrics["matched"],
                        metrics["phases"],
                        metrics["predicted"],
                    ]
                )
                if group != "all":
                    confusion.writerow([method, group, *[profile[i] for i in range(1, 5)]])
                for left in METHODS[:j]:
                    changed = sum(set(pred[left][s]) != set(pred[method][s]) for s in ids)
                    gains = sum(not scores[left][s] and scores[method][s] for s in ids)
                    losses = sum(scores[left][s] and not scores[method][s] for s in ids)
                    assert gains - losses == correct[method] - correct[left]
                    assert gains + losses <= changed
                    pairs.writerow(
                        [
                            left,
                            method,
                            group,
                            changed,
                            gains,
                            losses,
                            gains - losses,
                            pct(gains - losses),
                        ]
                    )
                if group == "all":
                    print(method, correct[method], n, pct(correct[method]), cnt, metrics["matched"])


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    compare(p.parse_args().base)
