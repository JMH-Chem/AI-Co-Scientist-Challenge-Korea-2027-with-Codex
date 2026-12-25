"""Choose one complete accepted hypothesis by penalized instrument fit.

Only the input-based records enter here. The candidate names are fixed for
every bank before the first comparison. Scoring takes place in another process.
"""

import argparse
import json
import math
from collections import Counter
from pathlib import Path

from pxrd.prototypes import ablation, adequacy, joint, reconsider, window
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit.select import read

REGISTERED = frozenset(("ablation", "root", "overlap", "centering", "prefit", "orbits", "wyckoff"))


def check_addition(base, item):
    if base["model"] is not None or "replacement" in item:
        raise ValueError("ablation can only revise the original public combination")
    if min(base["dev"], item["confirmation"]["old"]) <= adequacy.LIMIT:
        raise ValueError("public fit did not fail both absolute tests")
    rows, model = base["original"], item["model"]
    parents = model["parents"]
    if "witness" in model or not any(rows[:i] + rows[i + 1 :] == parents for i in range(len(rows))):
        raise ValueError("ablation must hold the other phases fixed")
    proof = item.get("ablation", {})
    for stage in ("old", "new"):
        if not all(
            math.isfinite(proof.get(stage, {}).get(name, math.nan)) for name in ("delta", "outside")
        ):
            raise ValueError("incomplete ablation comparison")
    if not ablation.supported(proof["new"]):
        raise ValueError("new phase lacks independent support")


def check_replacement(base, item):
    if not reconsider.inadequate(base) or "ablation" in item:
        raise ValueError("can only reindex a poorly explained generated phase")
    joint.assert_same_support(base["model"], item["model"])
    proof = item.get("replacement", {})
    if not all(
        math.isfinite(proof.get(key, math.nan))
        for key in ("old", "new", "penalty", "stressed", "outside")
    ):
        raise ValueError("incomplete generated phase comparison")
    cost = proof["penalty"]
    if (
        proof["old"] <= adequacy.LIMIT
        or proof["new"] != item["confirmation"]["new"]
        or cost != item["confirmation"]["penalty"]
        or not window.strong(proof["old"], proof["new"], cost)
        or proof["stressed"] - cost <= 120
        or proof["outside"] - cost <= 40
    ):
        raise ValueError("generated phase comparison does not meet the original criteria")


def choose(log, base, suggestions):
    if not 2 <= len(suggestions) or not REGISTERED.issuperset(suggestions):
        raise ValueError("expected at least two registered arms")
    validate_decisions(log, base)
    public = dict(base, model=None)
    costs = {}
    for name, item in suggestions.items():
        if base == item:
            continue
        outcome, _ = adequacy.decision(log, public, item)
        if outcome != "added":
            raise ValueError("challenger failed the comparison to the public combination")
        if name == "ablation":
            check_addition(base, item)
        else:
            check_replacement(base, item)
        proof = item["confirmation"]
        costs[name] = proof["new"] + proof["penalty"]
    if not costs:
        return "variants", base, 0
    best = min(costs, key=lambda arm: (costs[arm], arm))
    return best, suggestions[best], len(costs)


def combine(ids, fits, baseline, arms):
    expected = set(ids)
    if (
        not expected
        or len(ids) != len(expected)
        or fits.keys() != expected
        or any(list(bank) != ids for bank in (baseline, *arms.values()))
    ):
        raise ValueError("inconsistent, incomplete or reordered observations")
    totals, records = Counter(), {}
    for sid in ids:
        name, records[sid], n = choose(
            fits[sid], baseline[sid], {key: bank[sid] for key, bank in arms.items()}
        )
        totals[name] += 1
        totals["multiple"] += int(n > 1)
    return records, totals


def main(args):
    if args.arms != sorted(set(args.arms)) or not REGISTERED.issuperset(args.arms):
        raise ValueError("expected unique registered names in alphabetical order")
    ids = [item["sample_id"] for item in json.loads(args.samples.read_bytes())]

    def load(name):
        return read(Path(f"{name}-{args.key}") / "final.jsonl")

    records, counts = combine(
        ids, read(args.fits), load("variants"), {name: load(name) for name in args.arms}
    )
    with args.output.open("x") as out:
        for sid, item in records.items():
            print(json.dumps([sid, item], separators=(",", ":"), allow_nan=False), file=out)
    print(json.dumps(counts, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "key",
        choices=["n", "j"]
        + [f"{s}-{b}" for s in ("tune", "test") for b in ("full", "miss", "cross")],
    )
    for field in ("samples", "fits", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument("arms", nargs="+")
    main(parser.parse_args())
