"""Select one entire frozen proposal by the original BANDS fit regime."""

import argparse
import json
import re
from pathlib import Path

from pxrd.prototypes import bands, branches, reconsider
from pxrd.prototypes.priority import validate_decisions

ARMS = ("branches", "symprec")


def choose(log, base, suggestions, *, protected=False):
    if set(suggestions) != set(ARMS):
        raise ValueError("expected BRANCHES and SYMPREC")
    validate_decisions(log, base)
    previous, restored = (suggestions[name] for name in ARMS)
    if previous != base and restored != base:
        raise ValueError("overlapping changes")
    if reconsider.inadequate(base):
        if previous != base:
            raise ValueError("BRANCHES altered a poorly fitted generated phase")
        if restored == base:
            return "bands", base, 0
        bands.validate(log, base, restored)
        name = restored["model"].get("identifier", "")
        match = re.fullmatch(r"(?:refined-)?symprec-([0-9]{6})", name)
        if not match or int(match[1]) >= 32000:
            raise ValueError("unexpected restored library")
        return "symprec", restored, 1
    if restored != base:
        raise ValueError("SYMPREC outside its original regime")
    # This rechecks the protected public fallback, deletion evidence,
    # shared parents and both two-interval comparisons, as appropriate.
    split = dict.fromkeys(branches.ARMS, base)
    split["ensemble" if base["model"] is None else "fine"] = previous
    return branches.choose(log, base, split, protected=protected)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("scores", type=Path)
    folder = parser.parse_args().scores
    branches.verify(
        *(json.loads((folder / f"{name}.json").read_bytes()) for name in ("summary", *ARMS))
    )
