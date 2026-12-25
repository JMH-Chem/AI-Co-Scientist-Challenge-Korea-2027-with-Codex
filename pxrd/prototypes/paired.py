"""Paired synthetic checks for generated structures that may replace each other.

The solver has already frozen both lists before this module is invoked. Report
only aggregate counts, including losses among previously generated structures.
"""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

from pxrd.expand import audit
from pxrd.prototypes.check import check, consistent
from pxrd.prototypes.co_phases import validate as verify_parents
from pxrd.prototypes.complete import choose
from pxrd.prototypes.freeze import merge
from pxrd.prototypes.window import FRACTION, SPREAD
from pxrd.refit.catalogue_gap import BASE, validate
from pxrd.refit.evaluate import records
from pxrd.refit.withhold import omit


def signature(fit, fraction):
    if not choose(fit, fraction):
        return None
    return tuple(sorted(fit["model"]["parents"])), fit["model"]["cif"]


def score(item):
    target, old, new, hidden, limited, log, spread = item
    merge([old, new])
    if old["original"] != log["levels"][len(old["original"]) - 1]["rows"]:
        raise ValueError("expected the frozen public assignments")
    k, totals = check((target, old, hidden, limited, log, spread))
    previous = bool(totals["spread_ok" if spread else "loose_ok"])
    fraction = SPREAD if spread else FRACTION
    before, after = signature(old, fraction), signature(new, fraction)
    if new["model"]:
        trial = new["model"]
        verify_parents(trial, new["original"], log)
        witness = trial.get("witness", trial["parents"])
        if hidden in witness or (limited and any(i >= BASE for i in witness)):
            raise ValueError("withheld parent in comparison")
    if before == after:
        current = previous
    elif after is None:
        current = bool(totals["original"])
    else:
        current = bool(consistent(target, new["model"]))
    return k, Counter(
        n=1,
        previous_ok=int(previous),
        pooled_ok=int(current),
        changed=int(before != after),
        added=int(before is None and after is not None),
        removed=int(before is not None and after is None),
        gain=int(current and not previous),
        loss=int(previous and not current),
    )


def main(args):
    split = args.manifest.stem
    if split not in {"tune", "test"}:
        raise ValueError("synthetic evaluation only")
    truth = json.loads(args.manifest.read_text())
    ids = [f"{split}-{i:05}" for i in range(len(truth))]
    old, new, logs = (records(p, ids) for p in (args.previous, args.pooled, args.fits))
    limited = args.shift == "source"
    if limited:
        validate(truth, BASE)
        hidden = list(map(max, truth))
    elif args.shift == "single":
        hidden = omit(truth)
    else:
        hidden = [None] * len(truth)
    rows = (
        (target, old[s], new[s], h, limited, logs[s], args.spread)
        for target, s, h in zip(truth, ids, hidden, strict=True)
    )
    tally = {str(k): Counter() for k in (1, 2, 3, 4, "all")}
    with Pool(args.workers, initializer=audit.setup) as pool:
        for k, counts in pool.imap_unordered(score, rows, chunksize=8):
            tally[str(k)].update(counts)
            tally["all"].update(counts)
    result = tally["all"]
    if result["pooled_ok"] - result["previous_ok"] != result["gain"] - result["loss"]:
        raise ValueError("paired score mismatch")
    print(json.dumps(tally, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("manifest", "previous", "pooled", "fits"):
        p.add_argument(name, type=Path)
    p.add_argument("--shift", choices=("none", "single", "source"), required=True)
    p.add_argument("--workers", type=int, default=1)
    p.add_argument("--spread", action="store_true")
    main(p.parse_args())
