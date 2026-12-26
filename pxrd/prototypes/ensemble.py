"""Compare accepted public replacements on their common instrument refit.

No pooling of phases. The runner fixes the set of eligible methods once for
all observations, and freezes the complete decision file before evaluation.
"""

import argparse
import json
import math
from collections import Counter
from contextlib import closing
from pathlib import Path

from pxrd.library import connect, get_structure
from pxrd.prototypes import ablation, adequacy, freeze, replace, window, witness
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit.select import read

PRIORITY = ("replace", "tilt", "witness")


def check_witness(log, base, item):
    """Check support for every newly introduced public row and the generated phase."""
    outcome, _ = adequacy.decision(log, base, item)
    if outcome not in ("added", "rejected") or "witness" not in item["model"] or "ablation" in item:
        raise ValueError("expected a witnessed public replacement")
    proof = item["confirmation"]
    outside = item["two_bands"]["confirmation"]
    if (
        min(base["dev"], proof["old"]) <= adequacy.LIMIT
        or not math.isfinite(outside)
        or outside > proof["outside"] + 1e-7
        or outside - proof["penalty"] <= 40
    ):
        raise ValueError("invalid comparison with the public fit")
    expected = witness.changed_positions(base["original"], item["model"]["parents"])
    drops = item.get("removals", [])
    if [entry["position"] for entry in drops] != expected:
        raise ValueError("missing or misaligned phase-removal evidence")
    for drop in drops:
        if not all(math.isfinite(drop[k]) for k in ("delta", "outside")) or not ablation.supported(
            drop
        ):
            raise ValueError("a newly introduced phase was unsupported")


def choose(log, base, suggestions, *, protected=False):
    if len(suggestions) < 2 or not set(suggestions) <= set(PRIORITY):
        raise ValueError("expected two or more eligible methods")
    validate_decisions(log, base, *suggestions.values())
    costs = {}
    public = None
    for name in PRIORITY:
        if name not in suggestions or suggestions[name] == base:
            continue
        if protected:
            raise ValueError("the final public fallback had changed")
        item = suggestions[name]
        if name == "witness":
            check_witness(log, base, item)
        else:
            if "removals" in item:
                raise ValueError("unexpected co-phase evidence")
            # The absolute ceiling is a secondary control, not an eligibility test.
            replace.validate(log, base, item)
        proof = item["confirmation"]
        if public is not None and proof["old"] != public:
            raise ValueError("inconsistent public instrument fits")
        public = proof["old"]
        costs[name] = proof["new"] + proof["penalty"]
    if not costs:
        return "bands", base, 0
    best = min(costs, key=lambda name: (costs[name], PRIORITY.index(name)))
    return best, suggestions[best], len(costs)


def check_elements(db, log, item, required):
    """Also parse the submitted CIF and verify all retained public parents."""
    rows, model = freeze.selection(item, window.FRACTION, log)
    if model is None:
        raise ValueError("a changed submission must have a generated phase")
    symbols = set(model["elements"])
    for row in rows:
        symbols.update(get_structure(db, row + 1).symbol_set)
    if symbols != set(required):
        raise ValueError("co-phases and generated CIF do not explain the observed elements")


def combine(samples, fits, baseline, arms, db, fallback=None, *, selector=choose):
    ids = [sample["sample_id"] for sample in samples]
    if (
        not ids
        or len(set(ids)) != len(ids)
        or fits.keys() != set(ids)
        or any(list(group) != ids for group in (baseline, *arms.values()))
    ):
        raise ValueError("incomplete or reordered observations")
    protected = replace.protected(baseline, fallback) if fallback is not None else set()
    records, totals = {}, Counter()
    for sample, sid in zip(samples, ids, strict=True):
        options = {name: group[sid] for name, group in arms.items()}
        base, log = baseline[sid], fits[sid]
        name, records[sid], n = selector(log, base, options, protected=sid in protected)
        for item in options.values():
            if item != base:
                check_elements(db, log, item, sample["elements"])
        totals[name] += 1
        totals["multiple"] += int(n >= 2)
        totals["proposals"] += n
    return records, totals


def main(args):
    selector = choose
    if args.branches or args.routed:
        from pxrd.prototypes import branches, routed

        split = routed if args.routed else branches
        if tuple(args.arms) != split.ARMS:
            raise ValueError("wrong disjoint comparison inputs")
        selector = split.choose
    elif args.arms != [name for name in PRIORITY if name in args.arms] or len(args.arms) < 2:
        raise ValueError("expected unique eligible methods in the registered order")
    if (args.key in ("j", "n")) != (args.public is not None):
        raise ValueError("public fallback required for development only")

    def load(name):
        return read(Path(f"{name}-{args.key}") / "final.jsonl")

    with closing(connect()) as db:
        records, totals = combine(
            json.loads(args.samples.read_bytes()),
            read(args.fits),
            load("bands"),
            {name: load(name) for name in args.arms},
            db,
            read(args.public) if args.public else None,
            selector=selector,
        )
    with args.output.open("x") as out:
        for sid, item in records.items():
            print(json.dumps([sid, item], separators=(",", ":"), allow_nan=False), file=out)
    print(json.dumps(totals, sort_keys=True))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "key",
        choices=["n", "j"]
        + [f"{s}-{b}" for s in ("tune", "test") for b in ("full", "miss", "cross")],
    )
    for field in ("samples", "fits", "output"):
        parser.add_argument(field, type=Path)
    parser.add_argument(
        "arms", nargs="+", choices=(*PRIORITY, "fine", "ensemble", "branches", "symprec")
    )
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--branches", action="store_true")
    mode.add_argument("--routed", action="store_true")
    parser.add_argument("--public", type=Path)
    main(parser.parse_args())
