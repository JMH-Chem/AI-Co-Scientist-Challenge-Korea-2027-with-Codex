"""Cross-tabulate the frozen WYCKOFF tune changes and candidate reach.

Never infer an intersection from two marginal counts. Re-run the registered
78-case diagnostic and score both complete phase lists for each actual change.
No sample identity or truth record is exported.
"""

import json
from collections import Counter
from contextlib import closing
from pathlib import Path

from pxrd.expand import audit
from pxrd.expand.precompute import init
from pxrd.library import connect
from pxrd.prototypes import metric_reach as mr
from pxrd.prototypes import paired, wyckoff, wyckoff_reach
from pxrd.refit import run
from pxrd.refit.evaluate import records
from pxrd.refit.lineup import digest
from pxrd.refit.withhold import omit

DIRECTORY = Path("wyckoff-tune-miss")
REFERENCE = Path("wyckoff-reach.json")
FITS = Path("tune-metric-miss.jsonl")
OUTPUT = DIRECTORY / "final.jsonl"
SUMMARY = DIRECTORY / "summary.json"
PINNED = {
    **mr.PINNED,
    FITS: "c89edaff51cf87971c579024cbc8d9ca1a4d81ebaa5e44a814412571f044f9c2",
    OUTPUT: "733e0e89a8818261159a75cc0d6be2d16bbc22f3107c3883718bd03146bcd427",
    REFERENCE: "0c90331557d869bbd0eeeeeafe2246ae2adad87fa32b2441688782bab4de6eac",
    SUMMARY: "2946f2c96e9f861c0f02dddb129a536965813c7a16ab0cd1d2d2db76ecb83163",
    "wyckoff.json": wyckoff.DIGEST,
}


class Intersections:
    """Track previously scored changes without passing them to the search."""

    def __init__(self, changes, reach):
        self.changes = changes
        self.reach = reach
        self.tallies = {"active": Counter(), "new_other": Counter()}

    def __call__(self, co, model, tag, edges, target, stats):
        before = stats["new_other"]
        self.reach(co, model, tag, edges, target, stats)
        gain = stats["new_other"] - before
        if gain not in (0, 1):
            raise ValueError("expected an indicator of additional reach")
        # Keys refer only to the in-memory frozen records shared with mr.count.
        # No join on chemical formula or on the contents of a generated CIF.
        outcome = self.changes.get(id(model), {})
        self.tallies["active"].update(n=1, **outcome)
        if gain:
            self.tallies["new_other"].update(n=1, **outcome)


def recount():
    if any(digest(Path(name)) != expected for name, expected in PINNED.items()):
        raise ValueError("use only the registered masked synthetic tuning comparison")
    init()
    cases = json.loads(Path(mr.TRUTH).read_bytes())
    ids, _, profiles = run.read(Path("split/tune"))
    if len(cases) != 1200 or ids != [f"tune-{i:05}" for i in range(len(cases))]:
        raise ValueError("unexpected cohort")
    old, new, fit = (records(p, ids) for p in (Path(mr.SOURCE), OUTPUT, FITS))
    audit.setup()
    changes, totals = {}, Counter(n=len(ids))
    for sid, target, missing in zip(ids, cases, omit(cases), strict=True):
        original, tested = old[sid], new[sid]
        if original == tested:
            continue
        _, counts = paired.score((target, original, tested, missing, False, fit[sid], False))
        if not original["model"] or not counts["changed"] or id(original["model"]) in changes:
            raise ValueError("unexpected change of the incumbent")
        result = {k: counts[k] for k in ("changed", "gain", "loss")}
        changes[id(original["model"])] = result
        totals.update(result)
    registered = json.loads(SUMMARY.read_bytes())["all"]
    if any(totals[k] != registered[k] for k in ("n", "changed", "gain", "loss")):
        raise ValueError("the paired results did not reproduce")
    probe = Intersections(changes, wyckoff_reach.Reach(wyckoff.DIGEST))
    with closing(connect()) as db:
        reach = mr.count(cases, (old[k] for k in ids), profiles, db, mr.represented(), probe)
    if reach != json.loads(REFERENCE.read_bytes()):
        raise ValueError("the candidate analysis did not reproduce")
    return {"all": totals, **probe.tallies}


if __name__ == "__main__":
    print(json.dumps(recount(), sort_keys=True))
