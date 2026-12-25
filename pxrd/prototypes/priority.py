"""Take complete, independently frozen decisions in a fixed order.

All inputs are inference products. A winner contributes its entire mixture,
including the evidence for any co-phase change. Do not compare losses or
optimize thresholds when two generators disagree.
"""

import argparse
import json
from collections import Counter
from pathlib import Path

from pxrd.prototypes.co_phases import validate
from pxrd.prototypes.complete import choose
from pxrd.prototypes.window import FRACTION
from pxrd.refit.select import read


def validate_decisions(levels, baseline, *extensions):
    """Each extension must start from the identical fit and preserve WINDOW."""
    rows = baseline["original"]
    if not 1 <= len(rows) <= 4 or len(rows) != len(set(rows)) or min(rows) < 0:
        raise ValueError("invalid public rows")
    ref = levels["levels"][len(rows) - 1]
    for proposal in (baseline, *extensions):
        if proposal["original"] != ref["rows"] or proposal["dev"] != ref["dev"]:
            raise ValueError("different public fit")
        if proposal["model"] is not None:
            if not choose(proposal, FRACTION):
                raise ValueError("unapproved model in a final decision")
            validate(proposal["model"], rows, levels)
    if baseline["model"] is not None and any(item != baseline for item in extensions):
        raise ValueError("a generator changed the original WINDOW decision")


def select(levels, baseline, protected, diverse):
    """Do not move an acceptance of WINDOW or, next, PROTECTED."""
    validate_decisions(levels, baseline, protected, diverse)
    if baseline["model"] is not None:
        return "window", baseline
    if protected["model"] is not None:
        return ("both" if diverse["model"] is not None else "protected"), protected
    if diverse["model"] is not None:
        return "diverse", diverse
    return "public", baseline


def combine(fits, window, protected, diverse):
    if not fits or not fits.keys() == window.keys() == protected.keys() == diverse.keys():
        raise ValueError("inconsistent observation sets")
    totals, records = Counter(), {}
    for key in fits:
        source, records[key] = select(fits[key], window[key], protected[key], diverse[key])
        totals[source] += 1
    return records, totals


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for name in ("fits", "window", "protected", "diverse", "output"):
        parser.add_argument(name, type=Path)
    args = parser.parse_args()
    records, counts = combine(*map(read, [args.fits, args.window, args.protected, args.diverse]))
    with args.output.open("x") as f:
        for key, record in records.items():
            print(json.dumps([key, record], separators=(",", ":"), allow_nan=False), file=f)
    print(json.dumps(counts, sort_keys=True))
