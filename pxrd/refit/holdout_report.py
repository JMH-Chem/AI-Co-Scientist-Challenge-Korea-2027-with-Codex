"""Reconcile the two predeclared, disjoint public-coverage studies after grading.

The offline view is derived solely from registered aggregate counts. It does
not read any forecasts, individual structure files, or synthetic references.
"""

import argparse
import hashlib
import json
import re
from collections import Counter
from pathlib import Path

from pxrd.refit import holdout as study

SPLITS = ("common", "related", "unseen", "missing")
DISPLAY = (
    "missing",
    "hidden-weak",
    "related",
    "unseen",
    "common",
    *(f"{group}-{k}" for group in SPLITS for k in range(1, 5)),
)
OPTIONAL = {
    "related-missing-weak",
    "unseen-missing-weak",
    "common-weak",
    "related-weak",
    "unseen-weak",
    "hidden-weak",
}
SUFFIXES = ("", "_matches", "_hidden", "_gain", "_loss")


def check_counts(key, row, arms, baseline):
    expected = {"n", "phases"} | {a + suffix for a in arms for suffix in SUFFIXES}
    if not row and (key in ("related", "unseen") or key.rsplit("-", 1)[0] in ("related", "unseen")):
        return
    if set(row) != expected or any(type(v) is not int or v < 0 for v in row.values()):
        raise ValueError("unexpected aggregate fields")
    n, phases = row["n"], row["phases"]
    depth = key.rsplit("-", 1)[-1]
    if not 0 < n <= phases <= 4 * n or (depth.isdigit() and phases != int(depth) * n):
        raise ValueError("invalid group size")
    left = row[baseline]
    for arm in arms:
        right, matched, hidden, gain, loss = (row[arm + suffix] for suffix in SUFFIXES)
        if (
            gain > min(n - left, right)
            or loss > min(left, n - right)
            or (arm == baseline and (gain or loss))
            or hidden > matched
            or (key.startswith("common") and hidden)
            or (depth.isdigit() and matched < int(depth) * right)
        ):
            raise ValueError("impossible paired observations")


def check_subset(outer, inner):
    if any(v > outer.get(k, 0) for k, v in inner.items()):
        raise ValueError("inconsistent subpopulation")
    for key in inner:
        if key.endswith(("_matches", "_gain", "_loss", "_hidden")):
            continue
        if key not in ("n", "phases") and outer[key] - inner[key] > outer["n"] - inner["n"]:
            raise ValueError("impossible complementary count")


def audit(data, *, oblique):
    if set(data) != {"primary", "frozen", "groups"} or not re.fullmatch(
        "[a-f0-9]{64}", data["frozen"]
    ):
        raise ValueError("expected a sealed report")
    arms, optional = (study.OBLIQUE, "INCLINED") if oblique else (study.ARMS, "SYMPREC")
    groups = {key: Counter(block) for key, block in data["groups"].items()}
    required = {"all", *SPLITS} | {f"{g}-{i}" for g in SPLITS for i in range(1, 5)}
    if required - groups.keys() or groups.keys() - required - OPTIONAL:
        raise ValueError("unknown group layout")
    if optional in groups["all"]:
        arms += (optional,)
    baseline = "BANDS" if oblique else study.CONTROL
    for key, row in groups.items():
        check_counts(key, row, arms, baseline)
    study.check(groups, arms, oblique=oblique)
    if data["primary"] != study.effect(groups, oblique=oblique):
        raise ValueError("incorrect estimate or interval")
    for i in range(1, 5):
        if groups[f"related-{i}"] + groups[f"unseen-{i}"] != groups[f"missing-{i}"]:
            raise ValueError("inconsistent depth counts")
    for name in ("common", "related", "unseen"):
        check_subset(groups[name], groups.get(name + "-weak", {}))
        check_subset(groups.get(name + "-weak", {}), groups.get(name + "-missing-weak", {}))
    if groups.get("related-missing-weak", Counter()) + groups.get(
        "unseen-missing-weak", Counter()
    ) != groups.get("hidden-weak", Counter()):
        raise ValueError("inconsistent weak-phase totals")
    return dict(
        frozen=data["frozen"],
        primary=data["primary"],
        arms=arms,
        rows={k: groups[k] for k in DISPLAY if groups.get(k)},
    )


def load(path, pin, *, oblique):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError("unregistered score file")
    return dict(audit(json.loads(raw), oblique=oblique), sha256=pin)


def render(main, monocl, output):
    if main["frozen"] == monocl["frozen"]:
        raise ValueError("expected two separately registered studies")
    template = Path(__file__).with_name("holdout_report.html").read_text()
    payload = json.dumps([main, monocl], separators=(",", ":"), allow_nan=False)
    if template.count("__AGGREGATES__") != 1:
        raise ValueError("incorrect HTML template")
    with output.open("x") as out:
        out.write(template.replace("__AGGREGATES__", payload.replace("<", r"\u003c")))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("general_sha256")
    p.add_argument("oblique_sha256")
    p.add_argument("output", type=Path)
    args = p.parse_args()
    render(
        load(Path("holdout/score.json"), args.general_sha256, oblique=False),
        load(Path("oblique/score.json"), args.oblique_sha256, oblique=True),
        args.output,
    )
