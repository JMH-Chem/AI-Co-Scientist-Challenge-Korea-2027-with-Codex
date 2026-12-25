"""Test J's additional generated candidates on the already frozen transfer sample.

This is an extension to a previously observed synthetic comparison. Keep the
original detector profiles and J WINDOW export unchanged. Only RECONSIDER is
eligible to extend catalogue X. Never read a development verdict in this module.
"""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

from pxrd.expand import audit
from pxrd.refit import transfer

DRAW = "8957312856db118b988f525da8ce9912278b146ca70b4c30be3638f8c1d57fa8"
INITIAL = "7f8e686f05fd5f655504bdae7eae0cc7eb0cf56bada005f06542dd5874076622"
ARMS = ("WINDOW", "PROTECTED", "ADEQUATE", "RECONSIDER")
MANIFEST = "pool-frozen.json"


def registered(folder):
    previous = folder / "frozen.json"
    if transfer.digest(previous) != INITIAL:
        raise ValueError("original transfer register changed")
    reference = json.loads(previous.read_bytes())["j"]["WINDOW"]
    current = transfer.bank_exports(folder / "j", "j", ARMS)
    if current["WINDOW"] != reference:
        raise ValueError("J WINDOW changed")
    return current


def accumulate(rows):
    """Accumulate discordances relative to the single fixed comparison."""
    scores = {}
    for groups, hits in rows:
        if hits.keys() != {"j-" + arm for arm in ARMS}:
            raise ValueError("incomplete comparison")
        base = hits["j-WINDOW"]
        for group in groups:
            counts = scores.setdefault(group, Counter())
            counts["n"] += 1
            counts["WINDOW"] += int(base)
            for arm in ARMS[1:]:
                hit = hits["j-" + arm]
                counts[arm] += int(hit)
                counts[arm + "-gain"] += int(hit and not base)
                counts[arm + "-loss"] += int(base and not hit)
    return scores


def qualify(scores):
    """Require progress on transfer with no aggregate or weak-control harm."""
    first, second = scores["control"], scores["transfer"]
    weak_first, weak_second = scores["control-weak"], scores["transfer-weak"]
    for row, n, ok in (
        (first, 300, 295),
        (second, 300, 150),
        (weak_first, 125, 120),
        (weak_second, 123, 47),
    ):
        if (row["n"], row["WINDOW"]) != (n, ok):
            raise ValueError("original synthetic comparison not reproduced")
    return bool(
        first["RECONSIDER"] >= 295
        and second["RECONSIDER"] > 150
        and weak_first["RECONSIDER"] >= 120
        and weak_second["RECONSIDER"] >= 47
    )


def score(folder, expected, workers):
    manifest = folder / MANIFEST
    if transfer.digest(manifest) != expected or json.loads(manifest.read_bytes()) != registered(
        folder
    ):
        raise ValueError("extension not frozen or predictions changed")
    transfer.verify_draw(folder, DRAW)
    cases = json.loads((folder / "cases.json").read_bytes())
    transfer.validate(cases)
    stress = json.loads((folder / "stress.json").read_bytes())
    jobs = transfer.task_list(folder, cases, stress, tags=("j",), arms=ARMS)
    with Pool(workers, initializer=audit.setup) as pool:
        result = accumulate(pool.imap(transfer.evaluate, jobs, chunksize=2))
    return {"counts": result, "eligible": qualify(result)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--workers", type=int, default=1)
    actions = p.add_mutually_exclusive_group(required=True)
    actions.add_argument("--freeze", action="store_true")
    actions.add_argument("--score", metavar="MANIFEST_SHA256")
    args = p.parse_args()
    if args.freeze:
        frozen = registered(args.folder)
        path = args.folder / MANIFEST
        with path.open("x") as stream:
            json.dump(frozen, stream, indent=2)
        print(transfer.digest(path))
    else:
        print(json.dumps(score(args.folder, args.score, args.workers), indent=2))
