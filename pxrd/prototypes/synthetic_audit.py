"""Verify frozen post-VARIANTS synthetic trials by explicit CIF permutations.

This post hoc tool has no development, input-selection or prediction mode.
Use from precision after the study has closed. Only counts leave the process.
"""

import argparse
import hashlib
import json
from collections import Counter
from contextlib import closing
from functools import lru_cache
from itertools import permutations
from pathlib import Path

from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.expand.layer import open_bank
from pxrd.library import get_structure
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit.catalogue_gap import BASE, validate
from pxrd.refit.lineup import digest
from pxrd.refit.select import read
from pxrd.refit.withhold import omit

BASELINE = "variants"
ARMS = (
    "mono",
    "ablation",
    "geometry",
    "fourier",
    "root",
    "fisher",
    "overlap",
    "centering",
    "prefit",
    "shared",
    "partitions",
    "wyckoff",
    "bands",
)
CONDITIONS = ("full", "miss", "cross")
SOURCE = Path("../afdb")
TRUTH = {
    "split/tune.json": "273dfb749ca70c263a03a2d1d247ff8adb86936317898e98b76ecad3d7e3a80d",
    "split/test.json": "f9586af1130e845b14ac161841b7ca37811115d23a3d25e6805523df3d055f53",
    "../afdb/cross/tune.json": "d3902b923c2f8e93b44b23aefce1883e72b87ef3bed93971851072322e93a22f",
    "../afdb/cross/test.json": "1565fda62e58f9d209774b0e698b2538ac36f10fbd2696a5202c9c9d3ffb78ef",
}
DB = {
    "expanded.base.db": "d7b2aced3523277afb76153927046acc57a89335da4662380f44a59eab4c8129",
    "expanded.db": "8c684f95344acc62012734c927169235c00d665c9437364e1e6bb3570cbfcbc9",
}
FROZEN = {
    "tune-full": "b7504e011ac6140838e302c083bdf196620423da2349ea866c25747083e65fd2",
    "tune-miss": "c7ed621dd98f807fa22add45536ccec87b78b509c2fc1b2a15cf7a6ed5d4592d",
    "tune-cross": "d6e90eba52f0b7bf56cd23736dc93bd74fb8759f06afa86427007a504e58bcaf",
    "test-full": "79ff5e023b8d6b7ab0e4cfd2eb76c34479864a23de834ae369273645c911fb6a",
    "test-miss": "285908850aacbc7b3e92830e2e5ac3b1647a0bef7c00fa18f2da7e099addeae2",
    "test-cross": "093284e0713e93c3a8ce7f795a440bd7770296bf4c3e9d3307fa1245c955a16f",
}
SIZES = {"full": 1200, "miss": 1200, "cross": 600}
FIELDS = ("n", "previous_ok", "pooled_ok", "changed", "added", "removed", "gain", "loss")


def paths(part, kind):
    if kind == "cross":
        return SOURCE / "cross" / part, Path(f"cross-{part}-scale.jsonl")
    return Path("split") / part, Path(f"{part}-metric-{kind}.jsonl")


def increased(rows):
    """The single-withheld arm must increase strictly. All others are non-inferior in count."""
    delta = [r["pooled_ok"] - r["previous_ok"] for r in rows]
    if len(delta) != 3:
        raise ValueError("incomplete trial")
    return delta[0] >= 0 and delta[1] > 0 and delta[2] >= 0


def plan():
    next_round = []
    for name in ARMS:
        folders = [Path(f"{name}-tune-{bank}") for bank in CONDITIONS]
        passed = increased([json.loads((p / "summary.json").read_bytes())["all"] for p in folders])
        if name == "bands":
            passed &= increased(
                [json.loads((p / "increment.json").read_bytes())["all"] for p in folders]
            )
        if passed and name != "geometry":
            next_round.append(name)
        elif any(Path(f"{name}-test-{bank}").exists() for bank in CONDITIONS):
            raise ValueError(f"unexpected test trial for {name}")
    return {"tune": ARMS, "test": next_round}


def seal(checks):
    """Bind summaries to the actual inputs and full decisions before reparsing any labels."""
    files = {}

    def collect(path):
        if str(path) not in files:
            files[str(path)] = digest(path)
        return files[str(path)]

    for part, names in checks.items():
        for kind in CONDITIONS:
            key = f"{part}-{kind}"
            source, log = paths(part, kind)
            for arm in (BASELINE, *names):
                folder = Path(f"{arm}-{key}")
                manifest = folder / "frozen.sha256"
                if collect(manifest) != FROZEN[key] and arm == BASELINE:
                    raise ValueError("changed VARIANTS inputs")
                parent = Path(f"{'reindex' if arm == BASELINE else BASELINE}-{key}")
                required = {
                    log,
                    parent / "final.jsonl",
                    parent / "frozen.sha256",
                    source / "samples.json",
                    source / "profiles.npz",
                    folder / "final.jsonl",
                }
                if arm == "bands":
                    required.add(folder / "ceiling.jsonl")
                    collect(folder / "increment.json")
                templates = {
                    Path(x + ".json")
                    for x in (
                        "anrl",
                        "ordered",
                        "mono",
                        "partitions",
                        "wyckoff",
                        "axis-templates",
                        "alex",
                        "variants",
                    )
                }
                seen = set()
                for row in manifest.read_text().splitlines():
                    sha, rel = row.split("  ", 1)
                    path = Path(rel)
                    if path in seen or path not in required | templates or sha != collect(path):
                        raise ValueError(f"unexpected input in {manifest}")
                    seen.add(path)
                if not required <= seen:
                    raise ValueError(f"missing component in {manifest}")
                collect(folder / "summary.json")
    data = json.dumps(files, sort_keys=True, separators=(",", ":")).encode()
    return hashlib.sha256(data).hexdigest()


def perfect(matrix):
    n = len(matrix)
    if not 1 <= n <= 4 or any(len(row) != n for row in matrix):
        raise ValueError("expected a square correspondence matrix of one to four phases")
    matches = [all(matrix[i][j] for i, j in enumerate(order)) for order in permutations(range(n))]
    return any(matches)


def judge(db):
    matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)

    @lru_cache(maxsize=512)
    def structure(code):
        text = code if isinstance(code, str) else str(CifWriter(get_structure(db, code + 1)))
        item = Structure.from_str(text, fmt="cif")
        if not item.is_ordered:
            raise ValueError("disordered synthetic trial")
        return item

    def correct(target, candidate):
        rows, model = candidate
        offered = (*rows, model) if model is not None else rows
        if len(target) != len(offered):
            return False
        return perfect([[matcher.fit(structure(i), structure(j)) for j in offered] for i in target])

    return correct


def signature(record, log, absent):
    validate_decisions(log, record)
    model = record["model"]
    public = record["original"]
    rows = public if model is None else model["parents"]
    witness = [] if model is None else model.get("witness", [])
    if any(i == absent or not 0 <= i < BASE for i in (*public, *rows, *witness)):
        raise ValueError("withheld public row in synthetic prediction")
    return tuple(sorted(rows)), model["cif"] if model else None


def counts(first, second, old, new):
    changed = first != second
    if not changed and old != new:
        raise ValueError("same prediction with different verdicts")
    return dict(
        n=1,
        previous_ok=int(old),
        pooled_ok=int(new),
        changed=int(changed),
        added=int(first[1] is None and second[1] is not None),
        removed=int(first[1] is not None and second[1] is None),
        gain=int(new and not old),
        loss=int(old and not new),
    )


def check_tally(actual, stored):
    if set(stored) != set(actual):
        raise ValueError("missing stratum")
    for key, observed in actual.items():
        row = stored[key]
        if (
            set(row) != set(FIELDS)
            or not all(type(x) is int for x in row.values())
            or dict(observed) != row
        ):
            raise ValueError(f"disagreement with previous results in group {key}")


def compare(part, kind, arms, correct):
    inputs, log_path = paths(part, kind)
    labels = inputs.with_suffix(".json")
    if digest(labels) != TRUTH[str(labels)]:
        raise ValueError("unexpected synthetic source rows")
    targets = json.loads(labels.read_bytes())
    if kind == "cross":
        validate(targets, BASE)
    hidden = omit(targets) if kind == "miss" else [None] * len(targets)
    names = [BASELINE, *arms]
    if "bands" in arms:
        names.append("ceiling")
    files, summaries = {}, {}
    for name in names:
        root = Path(f"{'bands' if name == 'ceiling' else name}-{part}-{kind}")
        files[name] = read(root / ("ceiling.jsonl" if name == "ceiling" else "final.jsonl"))
        summaries[name] = root / "summary.json"
    logs = read(log_path)
    ids = [f"{part}-{i:05}" for i in range(SIZES[kind])]
    if (
        len(targets) != len(ids)
        or logs.keys() != set(ids)
        or any(list(f) != ids for f in files.values())
    ):
        raise ValueError("misaligned predictions")
    # Each entry in the printed table compares to VARIANTS. The additional
    # BANDS-vs-ceiling record is checked separately against its original file.
    comparisons = {name: (BASELINE, name) for name in names[1:]}
    if "bands" in arms:
        comparisons["increment"] = ("ceiling", "bands")
        summaries["increment"] = summaries["bands"].with_name("increment.json")
    totals = {name: {k: Counter() for k in ("1", "2", "3", "4", "all")} for name in comparisons}
    overlap = Counter()
    for sid, target, absent in zip(ids, targets, hidden, strict=True):
        choices = {name: signature(f[sid], logs[sid], absent) for name, f in files.items()}
        outcomes = {key: correct(target, key) for key in set(choices.values())}
        stats = {}
        for name, (a, b) in comparisons.items():
            x, y = choices[a], choices[b]
            stats[name] = counts(x, y, outcomes[x], outcomes[y])
            for group in (str(len(target)), "all"):
                totals[name][group].update(stats[name])
        for key in ("gain", "loss", "changed"):
            events = sum(stats[name][key] for name in arms if name != "geometry")
            overlap[key] += int(events > 0)
            overlap[key + "_multiple"] += int(events >= 2)
            overlap[key + "_sum"] += events
    for name, tally in totals.items():
        if name != "ceiling":
            check_tally(tally, json.loads(summaries[name].read_bytes()))
    base = json.loads(summaries[BASELINE].read_bytes())
    if base.keys() != totals[arms[0]].keys():
        raise ValueError("missing VARIANTS stratum")
    for group, row in base.items():
        if row["pooled_ok"] != totals[arms[0]][group]["previous_ok"]:
            raise ValueError("inconsistent VARIANTS count")
    return dict(results={name: dict(t["all"]) for name, t in totals.items()}, overlap=overlap)


def audit(pin):
    checks = plan()
    if seal(checks) != pin:
        raise ValueError("the trial digest does not match the registered one")
    if any(digest(SOURCE / name) != expected for name, expected in DB.items()):
        raise ValueError("unexpected AFLOW or base catalogue")
    with closing(open_bank(SOURCE)) as db:
        correct = judge(db)
        result = {
            f"{part}-{bank}": compare(part, bank, names, correct)
            for part, names in checks.items()
            for bank in CONDITIONS
        }
    if seal(checks) != pin:
        raise ValueError("a trial changed during the audit")
    return dict(pin=pin, results=result)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument("--seal", action="store_true")
    mode.add_argument("--verify")
    args = parser.parse_args()
    print(seal(plan()) if args.seal else json.dumps(audit(args.verify), sort_keys=True))
