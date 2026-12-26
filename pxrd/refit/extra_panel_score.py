"""After both freezes, count paired gains and overestimation on unseen formulas."""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from pxrd.expand import audit
from pxrd.refit import extra, extra_score
from pxrd.refit import extra_draw as panel
from pxrd.refit.evaluate import records
from pxrd.refit.lineup import digest
from pxrd.search import feature_draw
from pxrd.search.feature_score import matches

SEED = 20741117
BIN_LABELS = ("<2", "2-5", "5-10", "10+")
FORECAST = (
    "draw.sha256",
    "union.sha256",
    "train1.jsonl",
    "train-missing.jsonl",
    "train.json",
    "rm.jsonl",
    "rm-final.jsonl",
    "addition.jsonl",
    "predict.log",
)


def verify(folder, draw, pin):
    linked = folder / "inference"
    manifest = linked / "frozen.sha256"
    if digest(manifest) != pin:
        raise ValueError("unregistered predictions")
    items = [line.split("  ") for line in manifest.read_text().splitlines()]
    if [name for _, name in items] != list(FORECAST):
        raise ValueError("incorrect frozen panel")
    for sha, name in items:
        if digest(linked / name) != sha:
            raise ValueError("changed predictions or inputs")
    if items[0][0] != draw or items[1][0] != feature_draw.UNION:
        raise ValueError("inconsistent trial or public catalogue")
    log = (linked / "predict.log").read_text()
    if (
        log.count("PXRD_AUDIT_ACTIVE") < 8
        or "PXRD_AUDIT_DENIED" in log
        or "PXRD_AUDIT_CONFIGURATION_ERROR" in log
    ):
        raise ValueError("guard failed")
    return linked


def groups(cases, conditions, samples):
    pairs = [{} for _ in range(panel.PAIRS)]
    for j, (rows, marker, sample) in enumerate(zip(cases, conditions, samples, strict=True)):
        i, present, power, target = marker
        if (
            sample["sample_id"] != f"extra-{j:04}"
            or not 0 <= i < panel.PAIRS
            or not 0.005 <= power <= 0.2
            or present not in (0, 1)
            or present in pairs[i]
            or len(rows) != 2 + i % 2 + present
            or len(rows) != len(set(rows))
            or any(type(key) is not int or not 0 <= key < feature_draw.BASE for key in rows)
        ):
            raise ValueError("invalid pair or exposure")
        symbols = frozenset(sample["elements"])
        if symbols != extra.chemical(audit.db, rows):
            raise ValueError("inconsistent measured elements")
        pairs[i][present] = (sample["sample_id"], rows, power, target, symbols)
    used = set()
    for pair in pairs:
        if set(pair) != {0, 1}:
            raise ValueError("missing exposure")
        _, blank, power, target, symbols = pair[0]
        _, positive, *same = pair[1]
        if (
            same != [power, target, symbols]
            or positive != [*blank, target]
            or used.intersection(positive)
        ):
            raise ValueError("not a matched pair")
        used.update(positive)
    if len(used) != panel.ROWS:
        raise ValueError("unexpected source set")
    return pairs


def measure(exposure, is_positive, logs, selection, trials):
    sid, truth, _, target, _ = exposure
    log = logs[sid]
    original = extra.anchor(log, selection[sid])
    before = tuple(original["original"])
    changed = extra_score.accepted(log, original, trials[sid])
    after = changed or before
    k = len(truth)
    match = matches(truth)
    a, b = match(before), match(after)
    keys = Counter(
        n=1,
        rm=int(a),
        extra=int(b),
        gain=int(b and not a),
        loss=int(a and not b),
        added=int(bool(changed)),
        over_added=int(bool(changed) and len(after) > k),
        under_rm=int(len(before) < k),
        under_extra=int(len(after) < k),
        over_rm=int(len(before) > k),
        over_extra=int(len(after) > k),
    )
    if is_positive:
        main = len(before) == k - 1 and matches(truth[:-1])(before)
        offered = main and any(match(item) for item in extra.proposals(log, before))
        recovered = main and b
        if target != truth[-1] or (recovered and not offered):
            raise ValueError("inconsistent exposure or rescue")
        keys.update(parents=int(main), available=int(offered), recovered=int(recovered))
    return keys


def summarize(rows):
    result = Counter()
    for item in rows:
        result.update(item)
    if (
        result["extra"] - result["rm"] != result["gain"] - result["loss"]
        or result["added"] < result["gain"] + result["loss"]
    ):
        raise ValueError("inconsistent gain/loss counts")
    return dict(result)


def primary(data):
    rng = np.random.default_rng(SEED)
    stats = np.zeros(10000, dtype=int)
    for depth in ("3", "4"):
        record = data[depth]
        gained, lost, n = record["gain"], record["loss"], record["n"]
        if n != panel.PAIRS // 2:
            raise ValueError("unbalanced positive panel")
        resample = rng.multinomial(
            n, [gained / n, lost / n, 1 - (gained + lost) / n], size=len(stats)
        )
        stats += resample[:, 0] - resample[:, 1]
    positive = data["positive"]
    a, b = positive["gain"], positive["loss"]
    return {
        "difference": a - b,
        "pp": 100 * (a - b) / panel.PAIRS,
        "interval_pp": (np.percentile(stats, [2.5, 97.5]) * 100 / panel.PAIRS).tolist(),
        "p": float(binomtest(a, a + b).pvalue) if a + b else 1.0,
        "seed": SEED,
    }


def main(folder, draw, pin):
    linked = verify(folder, draw, pin)
    ids = [f"extra-{i:04}" for i in range(panel.SIZE)]
    logs, selection, trials = [records(linked / name, ids) for name in FORECAST[5:8]]
    feature_draw.verify_bank()
    feature_draw.verify_draw(folder, draw, labels=True)
    audit.setup()
    pairs = groups(
        *(
            json.loads((folder / name).read_bytes())
            for name in (*feature_draw.PRIVATE, feature_draw.INPUTS[0])
        )
    )
    results = {key: [] for key in ("positive", "blank", "3", "4", *BIN_LABELS)}
    for pair in pairs:
        for present, row in pair.items():
            values = measure(row, present, logs, selection, trials)
            results["positive" if present else "blank"].append(values)
            if present:
                results[str(len(row[1]))].append(values)
                label = BIN_LABELS[np.searchsorted([0.02, 0.05, 0.1], row[2], side="right")]
                results[label].append(values)
    totals = {k: summarize(v) for k, v in results.items()}
    out = dict(draw=draw, predictions=pin, counts=totals, primary=primary(totals))
    print(json.dumps(out, allow_nan=False, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("draw")
    parser.add_argument("pin")
    args = parser.parse_args()
    main(args.folder, args.draw, args.pin)
