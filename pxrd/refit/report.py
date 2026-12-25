"""Build a local, aggregate-only comparison from frozen official development scores."""

import argparse
import json
from pathlib import Path

GROUPS = (1000, 334, 333, 333)
TOTAL = sum(GROUPS)
ERRORS = ("absent", "lost", "count", "rank")


def unique(pairs):
    obj = dict(pairs)
    if len(obj) != len(pairs):
        raise ValueError("duplicate field or observation")
    return obj


def read(path):
    value = json.loads(Path(path).read_bytes(), object_pairs_hook=unique)
    if not isinstance(value, dict):
        raise ValueError("expected an object")
    return value


def count(value, limit):
    if type(value) is not int or not 0 <= value <= limit:
        raise ValueError("invalid count")
    return value


def score(data):
    samples = data["samples"]
    correct = count(data["correct"], TOTAL)
    if not isinstance(samples, dict) or any(type(v) is not bool for v in samples.values()):
        raise ValueError("expected official boolean sample results")
    if len(samples) != TOTAL or data["total"] != TOTAL or sum(samples.values()) != correct:
        raise ValueError("inconsistent official result")
    by = data["by_phase_count"]
    phases = []
    if set(by) != {"1", "2", "3", "4"}:
        raise ValueError("unexpected phase partition")
    for k, size in enumerate(GROUPS, 1):
        item = by[str(k)]
        n = count(item["correct"], size)
        if item["total"] != size or abs(item["accuracy_percent"] - 100 * n / size) > 1e-8:
            raise ValueError("inconsistent phase result")
        phases.append(n)
    if sum(phases) != correct:
        raise ValueError("phase counts do not sum to the total")
    return phases, {key for key in samples if samples[key]}


def summary(arms, errors):
    if len(arms) < 2:
        raise ValueError("compare at least two runs")
    labels, results, correct = [], [], []
    ids = None
    for name, file in arms:
        if not name.strip() or name in labels:
            raise ValueError("expected distinct names")
        data = read(file)
        phases, hits = score(data)
        if ids is None:
            ids = set(data["samples"])
        if ids != data["samples"].keys():
            raise ValueError("different observations")
        labels.append(name)
        results.append(phases)
        correct.append(hits)
    gained = [[len(b - a) for b in correct] for a in correct]
    breakdown = {}
    for name, path in errors:
        idx = labels.index(name)
        if idx in breakdown:
            raise ValueError("more than one breakdown per arm")
        diag = read(path)
        missed = [count(diag[field]["total"], TOTAL) for field in ERRORS]
        if sum(missed) + len(correct[idx]) != TOTAL or diag["correct"]["total"] != len(
            correct[idx]
        ):
            raise ValueError("inconsistent error breakdown")
        breakdown[idx] = missed
    return dict(labels=labels, groups=GROUPS, results=results, gained=gained, breakdown=breakdown)


def render(model):
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    payload = json.dumps(model, ensure_ascii=True, allow_nan=False).replace("<", r"\u003c")
    return template.replace("@@AGGREGATES@@", payload)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("--arm", nargs=2, metavar=("NAME", "SCORE"), action="append", required=True)
    parser.add_argument("--errors", nargs=2, metavar=("NAME", "AUDIT"), action="append", default=[])
    args = parser.parse_args()
    html = render(summary(args.arm, args.errors))
    with args.output.open("x", encoding="utf-8") as handle:
        handle.write(html)
