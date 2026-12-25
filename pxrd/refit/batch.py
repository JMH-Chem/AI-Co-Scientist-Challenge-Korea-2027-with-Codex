"""Freeze several new forecasts together before grading any of them.

The registry is used solely as an ordered list of prediction directories.
Rows are identified by their one-based line number. No sample identifiers,
per-sample outcomes, or individual CIF digests are exported.
"""

import argparse
import json
from pathlib import Path

from pxrd.refit.changes import signatures
from pxrd.refit.lineup import RUNS, check, decide, digest
from pxrd.refit.prior import locations
from pxrd.refit.report import TOTAL


def batch(root, registry, pinned, entries):
    if not entries:
        raise ValueError("no predictions")
    folders = list(locations(root, registry, pinned))
    info, candidates = {}, {}
    for tag, arm, expected in entries:
        if tag not in ("n", "j", "x") or arm not in RUNS:
            raise ValueError("unknown catalogue or method")
        suffix, variant = RUNS[arm]
        stem = tag + suffix
        name = stem + variant
        key = f"{tag}-{arm}"
        bank = root / f"{tag}db"
        folder = bank / "runs" / name
        if (
            key in candidates
            or folder in folders
            or folder.resolve() != folder.absolute()
            or check(bank, stem, name) != expected
        ):
            raise ValueError("duplicate, linked or unverified candidate")
        data = signatures(folder)
        if len(data) != TOTAL:
            raise ValueError("expected a complete forecast")
        info[key] = dict(stem=stem, name=name, sha256=expected)
        candidates[key] = data

    # decide() adds only eligible proposals to the comparison set. A one-case
    # change is withheld even if it is relative to a different database.
    earlier = {f"registry-{i}": signatures(p) for i, p in enumerate(folders, 1)}
    decisions = decide(earlier, candidates)
    if digest(registry) != pinned:
        raise ValueError("registry changed during comparison")
    for key, data in candidates.items():
        tag = key.split("-", 1)[0]
        record = info[key]
        bank = root / f"{tag}db"
        if (
            check(bank, record["stem"], record["name"]) != record["sha256"]
            or signatures(bank / "runs" / record["name"]) != data
        ):
            raise ValueError("prediction changed during comparison")
    return {
        "registry": dict(sha256=pinned, count=len(earlier), order=list(info)),
        **{k: {**record, **decisions[k]} for k, record in info.items()},
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("registry", type=Path)
    parser.add_argument("pinned")
    parser.add_argument(
        "--candidate", nargs=3, metavar=("BANK", "METHOD", "SHA256"), action="append", required=True
    )
    args = parser.parse_args()
    print(json.dumps(batch(Path.cwd(), args.registry, args.pinned, args.candidate), indent=2))
