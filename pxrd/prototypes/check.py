"""Check generated CIFs and public parents against a synthetic-only manifest."""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

from pymatgen.core import Structure

from pxrd.coverage import distinct_match
from pxrd.expand import audit
from pxrd.prototypes.co_phases import validate as verify_parents
from pxrd.prototypes.complete import choose
from pxrd.refit.catalogue_gap import BASE, validate
from pxrd.refit.evaluate import equivalent, records
from pxrd.refit.withhold import omit


def consistent(target, model):
    if len(target) != len(model["parents"]) + 1:
        return False
    trial = Structure.from_str(model["cif"], fmt="cif")
    if not trial.is_ordered or set(model["elements"]) != set(trial.symbol_set):
        raise ValueError("invalid proposed structure")
    parents = [audit.parse(r + 1) for r in model["parents"]]
    candidates = [*parents, trial]
    return distinct_match(
        [
            [i for i, item in enumerate(candidates) if audit.matcher.fit(audit.parse(r + 1), item)]
            for r in target
        ]
    )


def check(row):
    target, fit, hidden, limited, *source = row
    picks = fit["original"]
    if hidden in picks or (limited and any(i < 0 or i >= BASE for i in picks)):
        raise ValueError("omitted row present in prediction")
    k = len(target)
    ok = equivalent(target)(tuple(picks))
    n = Counter(n=1, original=int(ok), original_count=int(len(picks) == k))
    model = fit["model"]
    accept = False
    if model:
        parents = model["parents"]
        verify_parents(model, picks, source[0] if source else None)
        witness = model.get("witness", parents)
        if hidden in witness or (limited and any(i < 0 or i >= BASE for i in witness)):
            raise ValueError("omitted row in alternative public co-phases")
        accept = bool(consistent(target, model))
        n["proposed"] += 1
    levels = [("loose", 0.60), ("strict", 0.90), ("tight", 0.97)]
    if len(source) > 1 and source[1]:
        from pxrd.prototypes.window import SPREAD

        levels.append(("spread", SPREAD))
    for name, fraction in levels:
        changed = choose(fit, fraction)
        depth = len(model["parents"]) + 1 if changed else len(picks)
        n[name + "_changed"] += int(changed)
        n[name + "_ok"] += int(accept if changed else ok)
        n[name + "_gain"] += int(changed and accept and not ok)
        n[name + "_loss"] += int(changed and ok and not accept)
        n[name + "_count"] += int(depth == k)
    return k, n


def main(args):
    split = args.manifest.stem
    if split not in {"tune", "test"}:
        raise ValueError("synthetic evaluation only")
    truth = json.loads(args.manifest.read_text())
    ids = [f"{split}-{i:05}" for i in range(len(truth))]
    proposals = records(args.proposals, ids)
    if args.shift == "source":
        validate(truth, BASE)
        hidden = list(map(max, truth))
    elif args.shift == "single":
        hidden = omit(truth)
    else:
        hidden = [None] * len(truth)
    evidence = records(args.evidence, ids) if args.evidence else {}
    cases = (
        (t, proposals[sid], missing, args.shift == "source", evidence.get(sid), args.spread)
        for t, sid, missing in zip(truth, ids, hidden)
    )
    stats = {str(k): Counter() for k in [1, 2, 3, 4, "all"]}
    with Pool(args.workers, initializer=audit.setup) as pool:
        for k, result in pool.imap_unordered(check, cases, chunksize=8):
            stats[str(k)].update(result)
            stats["all"].update(result)
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("manifest", type=Path)
    p.add_argument("proposals", type=Path)
    p.add_argument("--shift", choices=("single", "source", "none"), required=True)
    p.add_argument("--evidence", type=Path)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--spread", action="store_true")
    main(p.parse_args())
