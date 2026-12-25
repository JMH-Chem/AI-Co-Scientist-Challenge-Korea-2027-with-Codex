"""Build a local, aggregate-only comparison from frozen official development scores."""

import argparse
import hashlib
import json
import re
from pathlib import Path

GROUPS = (1000, 334, 333, 333)
TOTAL = sum(GROUPS)
ERRORS = ("absent", "lost", "count", "rank")
GROUP_NAMES = ("generated", "difficult_fit", "weak", "disagreement", "remaining")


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


def registry(manifest, root=Path(".")):
    """Check a complete list of local scores before producing any comparisons."""
    items = []
    seen_names, seen_files = set(), set()
    for line in manifest.read_text(encoding="utf-8").splitlines():
        digest, filename, name = line.split("\t")
        if (
            not re.fullmatch(r"[0-9a-f]{64}", digest)
            or not re.fullmatch(r"(?:[a-z0-9_-]+/)*[a-z0-9_-]+-results\.json", filename)
            or not name.strip()
            or name != name.strip()
            or filename in seen_files
            or name in seen_names
        ):
            raise ValueError("invalid or repeated score record")
        path = root / filename
        if not path.resolve(strict=True).is_relative_to(root.resolve()):
            raise ValueError("official score outside the experiment folder")
        if hashlib.sha256(path.read_bytes()).hexdigest() != digest:
            raise ValueError(f"official score changed: {filename}")
        items.append((name, path))
        seen_files.add(filename)
        seen_names.add(name)
    if len(items) < 2:
        raise ValueError("compare at least two runs")
    return items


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


def review_model(data, phases, score_path):
    if hashlib.sha256(Path(score_path).read_bytes()).hexdigest() != data["official_sha256"]:
        raise ValueError("review does not describe this score")
    matrix = data["confusion"]
    if len(matrix) != 4 or any(len(row) != 4 for row in matrix):
        raise ValueError("expected four phase counts")
    for i, row in enumerate(matrix):
        if sum(count(v, GROUPS[i]) for v in row) != GROUPS[i] or row[i] < phases[i]:
            raise ValueError("inconsistent predicted phase counts")
    bins = data["groups"]
    if bins.keys() != set(GROUP_NAMES):
        raise ValueError("unexpected review group")
    rows = []
    for name in GROUP_NAMES:
        item = bins[name]
        n = count(item["n"], TOTAL)
        errors = count(item["errors"], n)
        rows.append([n, errors, count(item["wrong_count"], errors)])
    count_errors = TOTAL - sum(row[i] for i, row in enumerate(matrix))
    if [sum(col) for col in zip(*rows)] != [TOTAL, TOTAL - sum(phases), count_errors]:
        raise ValueError("inconsistent number of review cases")
    return dict(bins=rows, matrix=matrix)


def summary(arms, errors, reviews=(), phase_index=None):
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
        missed = [count(diag[field].get("total", 0), TOTAL) for field in ERRORS]
        # Some hybrids change a correct public prediction to a wrong one.
        # It did not fail at any earlier stage of public retrieval.
        lost = count(diag.get("replacement_loss", {}).get("total", 0), TOTAL)
        if lost:
            missed.append(lost)
        if sum(missed) + len(correct[idx]) != TOTAL or diag["correct"]["total"] != len(
            correct[idx]
        ):
            raise ValueError("inconsistent error breakdown")
        breakdown[idx] = missed
    review = {}
    for name, path in reviews:
        idx = labels.index(name)
        if idx in review:
            raise ValueError("duplicate review")
        review[idx] = review_model(read(path), results[idx], arms[idx][1])
    stability = None
    if phase_index is not None:
        from pxrd.refit.stability import paired

        stability = paired(read(phase_index), GROUPS, ids, results, correct)
    return dict(
        stability=stability,
        labels=labels,
        groups=GROUPS,
        results=results,
        gained=gained,
        breakdown=breakdown,
        review=review,
    )


def render(model):
    template = Path(__file__).with_suffix(".html").read_text(encoding="utf-8")
    payload = json.dumps(model, ensure_ascii=True, allow_nan=False).replace("<", r"\u003c")
    return template.replace("@@AGGREGATES@@", payload)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    inputs = parser.add_mutually_exclusive_group(required=True)
    inputs.add_argument("--arm", nargs=2, metavar=("NAME", "SCORE"), action="append")
    inputs.add_argument("--registry", type=Path, help="TSV of SHA-256, local score path and label")
    parser.add_argument("--errors", nargs=2, metavar=("NAME", "AUDIT"), action="append", default=[])
    parser.add_argument(
        "--review", nargs=2, metavar=("NAME", "REVIEW"), action="append", default=[]
    )
    parser.add_argument(
        "--phase-index", type=Path, help="after scoring only, read phase counts from target.json"
    )
    args = parser.parse_args()
    arms = registry(args.registry) if args.registry is not None else args.arm
    html = render(summary(arms, args.errors, args.review, args.phase_index))
    with args.output.open("x", encoding="utf-8") as handle:
        handle.write(html)
