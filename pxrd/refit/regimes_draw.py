"""One fresh composition panel after removing each earlier count pair once."""

import argparse
import json
from pathlib import Path

from pxrd.refit import counting_draw, holdout_draw
from pxrd.refit.lineup import digest
from pxrd.search import feature_draw

SEED = 20780513
SIZE = 600
PREVIOUS = 55612


def sid(i):
    return f"regimes-{i:04}"


def exclude(x, used, path, pin):
    """Recover source pairing from the fixed permutation, without reading observations."""
    if len(used) != counting_draw.PREVIOUS or digest(path) != pin:
        raise ValueError("unexpected counting source list")
    paired = {}
    cases = json.loads(path.read_bytes())
    for case, (j, _) in zip(cases, counting_draw.order(), strict=True):
        if not 1 <= len(case) <= 4 or any(
            type(k) is not int or not 0 <= k < holdout_draw.X_SIZE for k in case
        ):
            raise ValueError("wrong public rows")
        if paired.setdefault(j, case) != case:
            raise ValueError("different rows within a count pair")
    rows = [k for case in paired.values() for k in case]
    if len(paired) != SIZE or len(rows) != 1200 or len(set(rows)) != 1200:
        raise ValueError("expected 600 pairs and 1200 distinct public rows")
    formulas = {feature_draw.record(x, k)[0] for k in rows}
    if formulas & used or len(used | formulas) != PREVIOUS:
        raise ValueError("overlapping formulas")
    return used | formulas


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    for name in ("extra", "held", "oblique", "counting"):
        parser.add_argument(name, help=f"SHA-256 of the earlier {name} cases.json")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    counting_draw.generate(
        args.folder.absolute(),
        args.extra,
        args.held,
        args.oblique,
        args.workers,
        regimes=args.counting,
    )
