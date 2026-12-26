"""Recompute paired statistics from aggregate cells and render an offline report."""

import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

from pxrd.refit import counting as study
from pxrd.refit import holdout, holdout_report

RESULTS = ("both", "low_only", "high_only", "neither")
COUNTS = study.draw.COUNTS
SPLITS = holdout_report.SPLITS


def check_depths(groups):
    for k in range(1, 5):
        if groups[f"related-{k}"] + groups[f"unseen-{k}"] != groups[f"missing-{k}"]:
            raise ValueError("inconsistent hidden depth")
    for group in ("common", "related", "unseen"):
        holdout_report.check_subset(groups[group], groups.get(group + "-weak", {}))
        holdout_report.check_subset(
            groups.get(group + "-weak", {}), groups.get(group + "-missing-weak", {})
        )
    if groups.get("related-missing-weak", Counter()) + groups.get(
        "unseen-missing-weak", Counter()
    ) != groups.get("hidden-weak", Counter()):
        raise ValueError("inconsistent hidden weak counts")


def agreement_counts(agreement, arms, low, high):
    if agreement.keys() != low.keys() or low.keys() != high.keys():
        raise ValueError("different condition groups")
    for key, methods in agreement.items():
        if set(methods) != set(arms):
            raise ValueError("different paired methods")
        if low[key]["phases"] != high[key]["phases"]:
            raise ValueError("different phase totals")
        for a, row in methods.items():
            if (
                set(row) != set(RESULTS)
                or any(type(n) is not int or n < 0 for n in row.values())
                or sum(row.values()) != low[key]["n"]
                or low[key]["n"] != high[key]["n"]
                or row["both"] + row["low_only"] != low[key][a]
                or row["both"] + row["high_only"] != high[key][a]
            ):
                raise ValueError("incorrect agreement table")
    for a in arms:
        rows = {k: Counter(v[a]) for k, v in agreement.items()}
        check_depths(rows)
        for k, labels in (
            ("all", ("common", "missing")),
            ("missing", ("related", "unseen")),
            *((g, [f"{g}-{i}" for i in range(1, 5)]) for g in SPLITS),
        ):
            if rows[k] != sum((rows[key] for key in labels), Counter()):
                raise ValueError("unreconciled paired outcomes")


def tables(values, groups):
    support = [(i, j) for i in (-1, 0, 1) for j in (-1, 0, 1)]
    joint = {}
    for key, v in values.items():
        if (
            key not in {f"{label}-{k}" for label in ("related", "unseen") for k in range(1, 5)}
            or len(v) != len(support)
            or any(type(n) is not int or n < 0 for n in v)
        ):
            raise ValueError("unexpected paired histogram")
        joint[key] = Counter(dict(zip(support, v, strict=True)))
        for level, c in enumerate(COUNTS):
            row = groups[c][key]
            if sum(v) != row["n"]:
                raise ValueError("wrong paired stratum size")
            for value, field in ((1, "_gain"), (-1, "_loss")):
                n = sum(n for pair, n in joint[key].items() if pair[level] == value)
                if n != row[study.METHOD + field]:
                    raise ValueError("invalid paired margins")
    return joint


def audit(data):
    if (
        set(data) != {"frozen", "groups", "effect", "agreement"}
        or not re.fullmatch("[0-9a-f]{64}", data["frozen"])
        or set(data["groups"]) != {str(v) for v in COUNTS}
    ):
        raise ValueError("expected one frozen paired report")
    groups = {v: {k: Counter(row) for k, row in data["groups"][str(v)].items()} for v in COUNTS}
    arms = (*study.PRIMARY, study.METHOD)
    for key in ("FINE", "BRANCHES"):
        if key in groups[COUNTS[0]]["all"]:
            if key == "BRANCHES" and "FINE" not in arms:
                raise ValueError("missing FINE parent")
            arms += (key,)
    required = {"all", *SPLITS} | {f"{g}-{k}" for g in SPLITS for k in range(1, 5)}
    for rows in groups.values():
        if required - rows.keys() or rows.keys() - required - holdout_report.OPTIONAL:
            raise ValueError("unknown group layout")
        for name, row in rows.items():
            holdout_report.check_counts(name, row, arms, study.CONTROL)
        holdout.check(rows, arms, counting=True)
        check_depths(rows)
    agreement_counts(data["agreement"], arms, *groups.values())
    joint = tables(data["effect"]["strata"], groups)
    if study.effect(joint, groups) != data["effect"]:
        raise ValueError("incorrect paired estimates")
    return dict(data, arms=arms)


def render(path, pin, output):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError("unregistered score file")
    summary = dict(audit(json.loads(raw)), sha256=pin)
    template = Path(__file__).with_name("counting_report.html").read_text()
    if template.count("__DATA__") != 1:
        raise ValueError("invalid HTML template")
    payload = json.dumps(summary, allow_nan=False, separators=(",", ":")).replace("<", r"\u003c")
    with output.open("x") as f:
        f.write(template.replace("__DATA__", payload))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("score_sha256")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    render(Path("counting/score.json"), args.score_sha256, args.output)
