"""Seal a fresh single-exposure panel and measure the fixed three-way rule."""

import argparse
import json
from collections import Counter, defaultdict
from functools import partial
from multiprocessing import Pool
from pathlib import Path

from pxrd.expand import audit
from pxrd.refit import counting, holdout, transfer, weak_pairs
from pxrd.refit import regimes_draw as draw
from pxrd.refit.lineup import digest

INITIAL = (*counting.PRIMARY, "FINE", "SYMPREC")
STAGES = ("primary", "ensemble", "branches", "routed")
ARMS = (*INITIAL, "ENSEMBLE", "BRANCHES", "ROUTED")
COMPARATORS = ("BRANCHES", "SYMPREC")
SEED = 20780523


def entries(phase):
    if phase == "primary":
        return counting.entries(phase, primary=INITIAL)
    previous = [f"{name}.sha256" for name in STAGES[: STAGES.index(phase)]]
    return [*previous, f"j/{phase}.log", f"j/runs/j{phase}.sha256", *counting.decision_files(phase)]


def registration(folder, draw_pin, primary, ensemble, branches, routed):
    stages = dict(zip(STAGES, (primary, ensemble, branches, routed), strict=True))
    if not all(stages.values()):
        raise ValueError("the four forecasts are mandatory")
    ids = [draw.sid(i) for i in range(draw.SIZE)]
    return counting.register_panel(folder, draw_pin, stages, INITIAL, entries, ids=ids)


def aggregate(observations):
    """Check nested decisions on each observation before reducing any stratum."""
    totals = defaultdict(Counter)
    for groups, row in observations:
        values = row.copy()
        for result, left, right in (
            ("BRANCHES", "FINE", "ENSEMBLE"),
            ("ROUTED", *COMPARATORS),
        ):
            for field in ("", "_matches", "_hidden", "_gain", "_loss"):
                if (
                    row[result + field] + row["BANDS" + field]
                    != row[left + field] + row[right + field]
                ):
                    raise ValueError("disjoint forecasts did not reconcile")
        for name in COMPARATORS:
            gain = int(row["ROUTED"] and not row[name])
            loss = int(row[name] and not row["ROUTED"])
            values["gain_over_" + name] = gain
            values["loss_to_" + name] = loss
        for group in groups:
            totals[group].update(values)
    holdout.check(totals, ARMS, counting=True)
    for row in totals.values():
        if (
            sum(row["gain_over_" + name] for name in COMPARATORS) != row["ROUTED_gain"]
            or sum(row["loss_to_" + name] for name in COMPARATORS) != row["ROUTED_loss"]
        ):
            raise ValueError("overlap in paired changes")
    effect = holdout.paired_effect(totals, "ROUTED", "BANDS", SEED)
    return dict(primary=effect, groups=dict(totals))


def score(folder, pin, workers):
    path = folder / "frozen.json"
    if digest(path) != pin:
        raise ValueError("unregistered predictions")
    seals = json.loads(path.read_bytes())
    if tuple(seals["forecasts"]) != ARMS or seals != registration(
        folder, seals["draw"], **seals["stages"]
    ):
        raise ValueError("frozen predictions changed")
    holdout.draw.check_catalogue(Path("."), weak_pairs.X)
    holdout.manifest(folder, "draw.sha256", holdout.FILES, seals["draw"])
    cases = json.loads((folder / "cases.json").read_bytes())
    markers = json.loads((folder / "groups.json").read_bytes())
    holdout.draw.validate(cases, [label for label, _ in markers], half=True)
    ids = [draw.sid(i) for i in range(draw.SIZE)]
    jobs = transfer.comparison_jobs(folder, cases, markers, ids, {"j": ARMS})
    with Pool(workers, initializer=audit.setup) as pool:
        observations = pool.imap(partial(holdout.paired, control="BANDS"), jobs, chunksize=2)
        return dict(frozen=pin, **aggregate(observations))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--workers", type=int, default=1)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument(
        "--freeze", nargs=5, metavar=("DRAW", "PRIMARY", "ENSEMBLE", "BRANCHES", "ROUTED")
    )
    mode.add_argument("--score", help="registered digest of frozen.json")
    args = p.parse_args()
    if args.workers < 1:
        p.error("invalid worker count")
    root = args.folder.resolve(strict=True)
    if args.freeze:
        document = registration(root, *args.freeze)
        frozen = root / "frozen.json"
        with frozen.open("x") as out:
            json.dump(document, out, indent=2, allow_nan=False)
        print(digest(frozen))
    else:
        print(json.dumps(score(root, args.score, args.workers), allow_nan=False, indent=2))
