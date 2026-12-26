"""Require broad evidence for a reindexed phase against both competitors.

The alternative control applies the absolute ceiling to exactly the same
finalist. No scores, ranks or structural matches enter either decision.
"""

import argparse
import json
import math
from pathlib import Path

from pxrd.prototypes import adequacy, confirm, joint, reconsider, window
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit.select import read


def wide_check(a, old, model, comparison):
    """Repeat the same fit, then exclude the two most supportive intervals.

    SPREAD uses a lower relative threshold. Require the strict WINDOW
    comparison first, and check all values unaffected by the exclusion.
    """
    both = window.evidence(a, confirm.setup(a.y, a.db), old, model, spread=True)
    if both is None:
        return None
    if any(both[key] != comparison[key] for key in ("old", "new", "stressed", "penalty")):
        raise ValueError("two-window comparison changed the underlying fit")
    return both["outside"]


def validate(log, base, item, *, fine=False):
    """Check the recorded comparison to both competitors and return ceiling status."""
    if base["model"] is None or item["model"] is None or reconsider.inadequate(base) == fine:
        raise ValueError("wrong starting fit for generated-phase reindexing")
    joint.assert_same_support(base["model"], item["model"])
    label, _ = adequacy.decision(log, dict(base, model=None), item)
    if label not in ("added", "rejected"):
        raise ValueError("missing public comparison")
    replaced = item["replacement"]
    if (
        not all(
            math.isfinite(replaced[key]) for key in ("old", "new", "stressed", "outside", "penalty")
        )
        or (replaced["old"] <= adequacy.LIMIT) != fine
        or replaced["new"] != item["confirmation"]["new"]
        or replaced["penalty"] != item["confirmation"]["penalty"]
        or not window.strong(replaced["old"], replaced["new"], replaced["penalty"])
        or replaced["stressed"] - replaced["penalty"] <= 120
    ):
        raise ValueError("invalid generated-phase comparison")
    for key in ("confirmation", "replacement"):
        outside = item["two_bands"][key]
        if (
            not math.isfinite(outside)
            or outside - replaced["penalty"] <= 40
            or outside > item[key]["outside"] + 1e-7
            or item[key]["outside"] - replaced["penalty"] <= 40
        ):
            raise ValueError("insufficient evidence after two intervals")
    if fine and label != "added":
        raise ValueError("a better fit than an adequate generated phase must meet the ceiling")
    return label == "added"


def decide(old, fit, level, log, base, proposal, label, stats, *, fine=False):
    """Apply both one- and two-interval checks before any ceiling comparison."""
    if label not in ("added", "rejected"):
        return base, stats
    model = proposal["model"]
    joint.assert_same_support(base["model"], model)
    replacement = window.evidence(old, confirm.setup(old.y, old.db), fit, model)
    if replacement is None:
        return base, stats
    stats["relative"] += 1
    remaining = wide_check(old, fit, model, replacement)
    if remaining is None:
        return base, stats
    public = confirm.setup(old.y, old.db)
    reference = confirm.incumbent(public, level)
    original = wide_check(public, reference, model, proposal["confirmation"])
    if original is None:
        return base, stats
    result = dict(
        proposal,
        replacement=replacement,
        two_bands=dict(confirmation=original, replacement=remaining),
    )
    within = validate(log, base, result, fine=fine)
    if within != (label == "added"):
        raise ValueError("inconsistent original ceiling decision")
    stats["under_limit" if within else "over_limit"] += 1
    stats["replaced"] += 1
    return result, stats


def control(logs, base, proposals, *, validator=validate):
    """Construct the ceiling control from exactly the same search and winner."""
    if not base or list(proposals) != list(base) or base.keys() != logs.keys():
        raise ValueError("inconsistent observations")
    result = {}
    for sid, previous in base.items():
        item = proposals[sid]
        validate_decisions(logs[sid], previous)
        if previous == item or not validator(logs[sid], previous, item):
            result[sid] = previous
        else:
            result[sid] = item
    return result


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    for field in ("log", "baseline", "proposal", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument("--replace", action="store_true", help="check public replacements")
    args = parser.parse_args()
    validator = validate
    if args.replace:
        from pxrd.prototypes import replace

        validator = replace.validate
    records = control(read(args.log), read(args.baseline), read(args.proposal), validator=validator)
    with args.output.open("x") as f:
        for key, record in records.items():
            print(json.dumps([key, record], separators=(",", ":"), allow_nan=False), file=f)
