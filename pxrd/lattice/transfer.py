"""Describe anonymous AFLOW prototypes for local, intensity-aware archive retrieval.

The surrogate structures used here never enter the structure database or predictions.
"""

import argparse
import hashlib
import json
import re
import time
from collections import Counter
from pathlib import Path

import numpy as np
import orjson

from pxrd.expand.nomad import read
from pxrd.lattice.public import COLUMNS, Z

# The transfer requires a common ordered species assignment, not just an element set.
MAX_SPECIES = 8
COLUMNS_DTYPE = np.dtype(
    [
        ("id", "S28"),
        ("lengths_angles", "<f8", 6),
        ("prototype", "<i4"),
        ("library", "u1"),
        ("sg", "u1"),
        ("z", "u1", MAX_SPECIES),
        ("counts", "<u2", MAX_SPECIES),
    ]
)


def prototype(mainfile):
    """Retain the anonymous library label and the AFLOW site permutation."""
    parts = mainfile.split("/")
    family = next((x for x in parts if re.fullmatch("LIB[0-9]+_LIB", x)), "")
    name = parts[-2]
    if name.startswith("AFLOWDATA_"):
        if "_PAW_PBE_" in name:
            name = name.split("_PAW_PBE_")[-1]
        elif "_ICSD_" in name:
            name = "ICSD_" + name.rsplit("_", 1)[-1]
        elif "_ABCD_" in name:
            name = name[name.index("ABCD_") :]
        else:
            name = name.rsplit("_", 1)[-1]
    return int(family[3:-4]) if family else 0, name


def composition(material, nsites):
    formula = material["chemical_formula_reduced"]
    pairs = re.findall(r"([A-Z][a-z]?)(\d*)", formula)
    if "".join(a + b for a, b in pairs) != formula or not 0 < len(pairs) <= MAX_SPECIES:
        raise ValueError("unsupported formula")
    counts = {s: int(n or 1) for s, n in pairs}
    if (
        len(counts) != len(pairs)
        or counts.keys() != set(material["elements_exclusive"].split())
        or min(counts.values()) < 1
        or not 1 <= nsites <= 65535
        or nsites % sum(counts.values())
    ):
        raise ValueError("inconsistent formula")
    mult = nsites // sum(counts.values())
    symbols = sorted(counts)
    return [Z[s] for s in symbols], [counts[s] * mult for s in symbols]


def convert(root, folders, target):
    """Revisit exactly the entries from the lattice-only index, in original order."""
    start = time.monotonic()
    names = {}
    stats = Counter()
    chunks = []
    last = 0
    for folder in folders:
        spec = json.loads((folder / "origin.json").read_text())
        if spec["begin"] != last:
            raise ValueError("nonconsecutive pages")
        last = spec["end"]
        digest = hashlib.sha256()
        with np.load(folder / "keys.npz") as keys:
            ids = keys["ids"]
            if ids.dtype.itemsize > 28:
                raise ValueError("unexpected key size")
            sizes = keys["nsites"]
        rows = np.zeros(len(ids), COLUMNS_DTYPE)
        rows["id"] = ids
        pos = 0
        for page in range(spec["begin"], spec["end"]):
            part = read(root / f"meta-{page:05d}.json.gz")
            digest.update(orjson.dumps(part, option=orjson.OPT_SORT_KEYS))
            for record in part["data"]:
                if pos == len(rows) or record["entry_id"].encode() != ids[pos]:
                    continue
                row = rows[pos]
                pos += 1
                meta = record["results"]
                material = meta["material"]
                cell = meta["properties"]["structures"]["structure_original"]["lattice_parameters"]
                row["lengths_angles"] = [cell[c] for c in COLUMNS]
                try:
                    z, n = composition(material, int(sizes[pos - 1]))
                except (ValueError, KeyError, TypeError):
                    stats["unsupported"] += 1
                    continue
                key = prototype(record["mainfile"])
                row["prototype"] = names.setdefault(key, len(names) + 1)
                row["library"] = key[0]
                row["sg"] = material.get("symmetry", {}).get("space_group_number", 0)
                row["z"][: len(z)] = z
                row["counts"][: len(n)] = n
                stats[f"lib{key[0]}"] += 1
        if digest.hexdigest() != spec["sha256"] or pos != len(rows):
            raise ValueError("metadata diverged from the lattice search")
        chunks.append(rows)
        print(last, pos, len(names), dict(stats), round(time.monotonic() - start, 1), flush=True)
    data = np.concatenate(chunks)
    if len(np.unique(data["id"])) != len(data):
        raise ValueError("repeated metadata key")
    with target.open("xb") as dest:
        np.save(dest, data, allow_pickle=False)
    print("sha256", hashlib.sha256(data.tobytes()).hexdigest(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("target", type=Path)
    p.add_argument("folders", type=Path, nargs="+")
    args = p.parse_args()
    convert(args.root, args.folders, args.target)
