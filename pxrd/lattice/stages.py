"""Audit calculation folders and select orphan public AFLOW records.

This is a separate catalogue. A different stage can be used only if that
public calculation folder has no usable second relaxation. No predictions or
validation references enter this step.
"""

import argparse
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from time import monotonic

from pxrd.expand.nomad import read, validate
from pxrd.lattice.public import COLUMNS, Z
from pxrd.library import eligible, masks

# Later electronic calculations normally preserve the final relaxed cell.
PRIORITY = ("relax2", "static", "bands", "relax1")


def location(path):
    parent, _, file = path.rpartition("/")
    parts = file.split(".")
    if not parent or parts[:2] != ["vasprun", "xml"] or len(parts) < 3:
        return None
    if parts[2] not in PRIORITY:
        return None
    return parent, PRIORITY.index(parts[2])


def usable(row, allowed):
    try:
        results = row["results"]
        names = results["material"]["elements_exclusive"].split()
        cell = results["properties"]["structures"]["structure_original"]["lattice_parameters"]
        if (
            not names
            or not all(s in Z for s in names)
            or not eligible(allowed, names)
            or int(row["optimade"]["nsites"]) < 1
        ):
            return False
        return all(0 < float(cell[v]) < math.inf for v in COLUMNS)
    except (KeyError, ValueError, TypeError):
        return False


def collect(rows, allowed, labels, folders, stats):
    for row in rows:
        stats["raw"] += 1
        slot = location(row.get("mainfile", ""))
        if slot is None:
            stats["unknown"] += 1
            continue
        folder, rank = slot
        name = PRIORITY[rank]
        stats["records_" + name] += 1
        if not usable(row, allowed):
            continue
        stats["eligible_" + name] += 1
        old = folders.get(folder, 0)
        if old & (1 << rank):
            stats["repeated_" + name] += 1
        folders[folder] = old | (1 << rank)
        if rank == 0:
            labels.pop(folder, None)
        elif not old & 1:
            candidate = rank, row["entry_id"]
            labels[folder] = min(labels.get(folder, candidate), candidate)


def study(root, inputs, output):
    allowed = masks([s["elements"] for s in json.loads((inputs / "samples.json").read_text())])
    files = sorted(root.glob("meta-*.json.gz"))
    stats = Counter()
    folders = {}
    labels = {}
    cursor = total = None
    start = monotonic()
    for idx, file in enumerate(files):
        if (idx and not cursor) or file.name != f"meta-{idx:05d}.json.gz":
            raise ValueError("missing or extraneous public page")
        page = read(file)
        cursor, total = validate(page, cursor, total)
        collect(page["data"], allowed, labels, folders, stats)
        if idx % 100 == 99:
            print(idx + 1, len(folders), round(monotonic() - start, 1), flush=True)
    if not files or stats["raw"] != total:
        raise ValueError("incomplete NOMAD snapshot")
    hist = Counter(folders.values())
    summary = {
        "+".join(p for j, p in enumerate(PRIORITY) if 1 << j & mask): n
        for mask, n in sorted(hist.items())
    }
    if len(labels) != sum(n for mask, n in hist.items() if not mask & 1):
        raise RuntimeError("inconsistent orphan list")
    selected = {label: PRIORITY[rank] for rank, label in labels.values()}
    if len(selected) != len(labels) or "relax2" in selected.values():
        raise RuntimeError("duplicate or ineligible stage")
    blob = json.dumps(selected, sort_keys=True, separators=(",", ":")).encode()
    with output.open("xb") as f:
        f.write(blob)
    print(
        json.dumps(
            dict(
                stats=stats,
                folders=len(folders),
                stages=summary,
                alternatives=len(selected),
                selected=Counter(selected.values()),
                sha256=hashlib.sha256(blob).hexdigest(),
            ),
            indent=2,
        )
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--inputs", type=Path, default=Path("pxrd-challenge/inputs"))
    args = p.parse_args()
    study(args.root, args.inputs, args.output)
