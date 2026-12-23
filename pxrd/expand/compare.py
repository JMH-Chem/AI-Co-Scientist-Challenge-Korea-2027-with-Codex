"""Reconcile the two complete validation runs, using identical IDs and denominators."""

import argparse
import csv
from collections import Counter, defaultdict
from pathlib import Path

from pxrd.report import METHODS, check, read


def grouped_sources():
    groups = defaultdict(Counter)
    shards = read("source_stats.json")
    assert len(shards) == 95
    for name, stats in shards.items():
        label = "alex" if name.startswith(("alex", "pbe")) else name
        groups[label].update(stats)
    with open("databases.csv", "w", newline="") as out:
        wr = csv.writer(out)
        wr.writerow(
            [
                "source",
                "raw",
                "same_source_id",
                "rows",
                "eligible",
                "duplicates",
                "kept",
                "no_peaks",
            ]
        )
        for name, counts in [*groups.items(), ("total", sum(groups.values(), Counter()))]:
            assert counts["eligible"] == counts["kept"] + counts["duplicates"]
            wr.writerow(
                [
                    name,
                    counts["rows"] + counts["hf_same_id"],
                    counts["hf_same_id"],
                    *[counts[k] for k in ("rows", "eligible", "duplicates", "kept", "no_peaks")],
                ]
            )


def stats(paths, target, name):
    if name == "ceiling":
        return [read(path / "coverage.json") for path in paths]
    results = []
    for path in paths:
        outcome = read(path / f"{name}-results.json")
        prediction = read(path / "runs" / name / "predictions.json")
        check(target, prediction, outcome)
        results.append((outcome["samples"], prediction, read(path / "partial.json")[name]))
    return results


def compare(base):
    paths = [Path(base), Path(".")]
    target = read("pxrd-challenge/reference/target.json")
    assert target == read(paths[0] / "pxrd-challenge/reference/target.json")
    grouped_sources()
    with open("progressive.csv", newline="") as f:
        cumulative = {(r["added_source"], r["phases"]): r for r in csv.DictReader(f)}
    with open("errors.csv", newline="") as f:
        errors = {(r["method"], r["phases"]): r for r in csv.DictReader(f)}
    fields = [
        "method",
        "phases",
        "total",
        "before",
        "after",
        "before_pct",
        "after_pct",
        "delta_pp",
        "count_before",
        "count_after",
        "phases_before",
        "phases_after",
        "gains",
        "losses",
    ]
    ceilings = {}
    with open("delta.csv", "w", newline="") as out:
        wr = csv.writer(out)
        wr.writerow(fields)
        for name in ["ceiling", *METHODS]:
            left, right = stats(paths, target, name)
            for k in ["1", "2", "3", "4", "all"]:
                groups = list("1234") if k == "all" else [k]
                ids = [s for s, items in target.items() if str(len(items)) in groups]
                n = len(ids)

                def metric(x, category, groups=groups):
                    return sum(x[g][category] for g in groups)

                if name == "ceiling":
                    hits = [metric(x, "structure") for x in [left, right]]
                    components = [metric(x, "present_phases") for x in [left, right]]
                    assert all(metric(x, "total") == n for x in [left, right])
                    # The second calculation visits the candidates in source order.
                    # Both must give the same answer for the complete catalogue.
                    last = cumulative["wbm", k]
                    assert int(last["structure"]) == hits[1]
                    assert int(last["present_phases"]) == components[1]
                    ceilings[k] = (hits, components)
                    equal = ["", ""]
                    gains = losses = ""
                else:
                    hits = [sum(x[0][s] for s in ids) for x in [left, right]]
                    components = [metric(x[2], "matched") for x in [left, right]]
                    for key, values, limit in zip(
                        ("structure", "phases"), [hits, components], ceilings[k]
                    ):
                        if any(a > b for a, b in zip(values, limit)):
                            raise ValueError((name, k, key, values, limit))
                    equal = [
                        sum(len(x[1].get(s, [])) == len(target[s]) for s in ids)
                        for x in [left, right]
                    ]
                    gains = sum(right[0][s] and not left[0][s] for s in ids)
                    losses = sum(left[0][s] and not right[0][s] for s in ids)
                    assert gains - losses == hits[1] - hits[0]
                    err = errors[name, k]
                    assert int(err["correct"]) == hits[1]
                    assert int(err["outside_db"]) == n - ceilings[k][0][1]
                    assert (
                        sum(int(err[v]) for v in ("wrong_count_in_db", "wrong_structure_in_db"))
                        == ceilings[k][0][1] - hits[1]
                    )
                wr.writerow(
                    [
                        name,
                        k,
                        n,
                        *hits,
                        *[f"{100 * h / n:.4f}" for h in [*hits, hits[1] - hits[0]]],
                        *equal,
                        *components,
                        gains,
                        losses,
                    ]
                )


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("base", type=Path)
    compare(p.parse_args().base)
