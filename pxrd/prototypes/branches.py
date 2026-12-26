"""Disjoint decisions on an already generated phase or on an all-public fit."""

import argparse
import json
from pathlib import Path

from pxrd.prototypes import bands, replace
from pxrd.prototypes.priority import validate_decisions

ARMS = ("fine", "ensemble")


def choose(log, base, suggestions, *, protected=False):
    """Reject cross-branch edits. Copy the entire independently validated decision."""
    if set(suggestions) != set(ARMS):
        raise ValueError("both FINE and ENSEMBLE are required")
    validate_decisions(log, base)
    fine, public = (suggestions[k] for k in ARMS)
    if base["model"] is not None:
        if public != base:
            raise ValueError("ENSEMBLE changed an existing generated phase")
        if fine != base:
            bands.validate(log, base, fine, fine=True)
            return "fine", fine, 1
    else:
        if fine != base:
            raise ValueError("FINE changed a public fit")
        if public != base:
            if protected:
                raise ValueError("the final public fallback had changed")
            # Both qualified ENSEMBLE arms replace one weak public phase.
            replace.validate(log, base, public)
            return "ensemble", public, 1
    return "bands", base, 0


def verify(baseline, fine, ensemble):
    """Check gains, losses and edits by stratum from three independently paired scores.

    baseline, fine and ensemble compare the combined decision against the named
    comparator. Only run after the predictions have been frozen.
    """
    strata = {"all", "1", "2", "3", "4"}
    if any(set(rows) != strata for rows in (baseline, fine, ensemble)):
        raise ValueError("expected complete stratum counts")
    for key in sorted(strata):
        a, b, c = (rows[key] for rows in (baseline, fine, ensemble))
        for group in (a, b, c):
            if (
                any(type(v) is not int or not 0 <= v <= a["n"] for v in group.values())
                or group["n"] != a["n"]
                or group["pooled_ok"] != a["pooled_ok"]
                or group["gain"] + group["loss"] > group["changed"]
                or group["gain"] - group["loss"] != group["pooled_ok"] - group["previous_ok"]
                or group["gain"] > group["pooled_ok"]
                or group["loss"] > group["n"] - group["pooled_ok"]
            ):
                raise ValueError(f"inconsistent paired score for {key}")
        if any(a[k] != b[k] + c[k] for k in ("gain", "loss", "changed", "added", "removed")) or (
            a["pooled_ok"] + a["previous_ok"] != b["previous_ok"] + c["previous_ok"]
        ):
            raise ValueError(f"not disjoint in stratum {key}")
    for rows in (baseline, fine, ensemble):
        for field, total in rows["all"].items():
            if sum(rows[k][field] for k in "1234") != total:
                raise ValueError(f"incorrect stratum sum for {field}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path)
    folder = parser.parse_args().scores
    verify(*(json.loads((folder / f"{name}.json").read_bytes()) for name in ("summary", *ARMS)))
