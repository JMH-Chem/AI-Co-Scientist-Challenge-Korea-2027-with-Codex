"""Require a low absolute residual after the relative WINDOW checks.

Preserve earlier WINDOW decisions, including the complete public fallback.
The fixed numerical ceiling is the existing 1.09 search trigger, applied
to the refined alternative with the internal-coordinate penalty included.
"""

import argparse
import json
import math
from collections import Counter
from pathlib import Path

from pxrd.prototypes.priority import validate_decisions
from pxrd.prototypes.window import strong
from pxrd.refit.select import read

LIMIT = 1.09 * 8501


def decision(log, baseline, alternative):
    validate_decisions(log, baseline, alternative)
    if baseline["model"] is not None:
        return "preserved", baseline
    model = alternative["model"]
    if model is None:
        return "public", baseline
    report = alternative.get("confirmation", {})
    keys = ("old", "new", "stressed", "outside", "penalty")
    if not all(math.isfinite(report.get(k, math.nan)) for k in keys):
        raise ValueError("incomplete window verification")
    cost = report["penalty"]
    if (
        cost != model.get("penalty", 0)
        or not strong(alternative["dev"], model["dev"], cost)
        or not strong(report["old"], report["new"], cost)
        or report["stressed"] - cost <= 120
        or report["outside"] - cost <= 40
    ):
        raise ValueError("window checks did not pass")
    if report["new"] + cost > LIMIT:
        return "rejected", baseline
    return "added", alternative


def filter_decisions(fits, baseline, alternatives):
    if not fits or not fits.keys() == baseline.keys() == alternatives.keys():
        raise ValueError("unmatched observations")
    counts, result = Counter(), {}
    for name, log in fits.items():
        group, result[name] = decision(log, baseline[name], alternatives[name])
        counts[group] += 1
    return result, counts


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("log", "window", "proposals", "output"):
        parser.add_argument(field, type=Path)
    args = parser.parse_args()
    records, counts = filter_decisions(*map(read, [args.log, args.window, args.proposals]))
    with args.output.open("x") as f:
        for sid, item in records.items():
            print(json.dumps([sid, item], separators=(",", ":"), allow_nan=False), file=f)
    print(json.dumps(counts, sort_keys=True))
