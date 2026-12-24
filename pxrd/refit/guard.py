"""Limit acceptance of a lattice-scale nuisance term to substantial improvements."""

import argparse
import json
from pathlib import Path

from pxrd.refit.select import read


def ratios(original, trial):
    """Fraction of mismatch beyond counting noise explained by each replacement."""
    if original["rows"] != trial["rows"] and "shifted" not in trial:
        raise ValueError("unexpected change to unscaled rows")
    if "shifted" not in trial:
        return 0.0
    if (
        trial["shifted"] not in trial["rows"]
        or trial["previous_dev"] != original["dev"]
        or len(original["rows"]) != len(trial["rows"])
    ):
        raise ValueError("inconsistent scale proposals")
    improvement = original["dev"] - trial["dev"]
    return improvement / max(80.0, original["dev"] - 8501)


def apply(original, refined, minimum):
    a, b = original["levels"], refined["levels"]
    if len(a) != len(b) or any(
        original[key] != refined[key] for key in ("elements", "counts", "candidates", "initial")
    ):
        raise ValueError("different scans or catalogues")
    result = dict(refined)
    result["levels"] = [
        v if (u["missing"] > v["missing"] or ratios(u, v) >= minimum) else u for u, v in zip(a, b)
    ]
    for j, item in enumerate(result["levels"]):
        if item["rows"] not in result["shortlist"][j]:
            raise ValueError("missing level choice")
    return result


def main(args):
    source = read(args.old)
    other = read(args.new)
    if source.keys() != other.keys() or not 0 <= args.fraction <= 1.0:
        raise ValueError("mismatched observations or invalid threshold")
    kept = total = 0
    with args.output.open("x") as f:
        for sid, old in source.items():
            new = other[sid]
            guarded = apply(old, new, args.fraction)
            total += sum("shifted" in s for s in new["levels"])
            kept += sum("shifted" in s for s in guarded["levels"])
            print(json.dumps([sid, guarded], allow_nan=False, separators=(",", ":")), file=f)
    print(kept, "of", total, "shifted proposals retained as winners", flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("old", type=Path)
    p.add_argument("new", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--fraction", type=float, default=0.60)
    main(p.parse_args())
