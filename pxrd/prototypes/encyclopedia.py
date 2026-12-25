"""Extract anonymous conventional cells from the Apache-2.0 AFLOW encyclopedia.

Only the geometry is retained. No mixture, detector signal, benchmark structure
or evaluation result participates in the selection of prototypes.
"""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
import spglib
from pymatgen.core import Structure

SOURCE = "aflow_prototype_encyclopedia"
EDITION = "223d57d15e6b41247e736aef040abb7e95facd6beb3426f6177afc0ee253bc3e"


def checksum(root, files):
    digest = hashlib.sha256()
    for path in files:
        for item in (path, path.with_name("aflow.cif")):
            digest.update(str(item.relative_to(root)).encode() + b"\0")
            digest.update(hashlib.sha256(item.read_bytes()).digest())
    return digest.hexdigest()


def family(sg):
    if 195 <= sg <= 230:
        return "cubic"
    if 75 <= sg < 195:
        return "axial"
    if 16 <= sg < 75:
        return "ortho"
    if 3 <= sg < 16:
        return "oblique"
    raise ValueError("unsupported space group")


def describe(structure, info):
    if not structure.is_ordered:
        return "partial"
    group = spglib.get_symmetry_dataset(
        (structure.lattice.matrix, structure.frac_coords, structure.atomic_numbers), symprec=0.01
    )
    if group is None or group.number != info["space_group_number"]:
        return "symmetry"
    numbers = group.std_types
    expected = int(info["pearson_symbol"][2:])
    if info["pearson_symbol"].startswith("hR"):
        expected *= 3
    if len(numbers) != expected or not 1 <= expected <= 48:
        return "multiplicity"
    labels = {v: k for k, v in enumerate(dict.fromkeys(numbers))}
    if len(labels) != info["number_of_species"] or not 1 <= len(labels) <= 4:
        return "species"
    cell = group.std_lattice
    frac = group.std_positions % 1
    volume = np.linalg.det(cell)
    if not np.isfinite(frac).all() or not 1 < volume / expected < 200:
        return "geometry"
    if expected > 1:
        distance = Structure(cell, numbers, frac).distance_matrix
        np.fill_diagonal(distance, np.inf)
        if np.min(distance) < 0.5:
            return "geometry"
    return dict(
        identifier="anrl-" + info["uid"],
        family=family(group.number),
        cell=(cell / volume ** (1 / 3)).tolist(),
        frac=frac.tolist(),
        sites=[labels[v] for v in numbers],
    )


def extract(root, output):
    files = sorted(root.glob("data/*/info.json"))
    if len(files) != 2124 or checksum(root, files) != EDITION:
        raise ValueError("use the pinned AFLOW encyclopedia release")
    models = []
    reasons, counts, parts = Counter(), Counter(), Counter()
    for path in files:
        info = json.loads(path.read_bytes())
        parts[info["part"]] += 1
        if info["space_group_number"] < 3 or info["number_of_species"] > 4:
            reasons["scope"] += 1
            continue
        pearson = info["pearson_symbol"]
        if int(pearson[2:]) * (3 if pearson.startswith("hR") else 1) > 48:
            reasons["size"] += 1
            continue
        try:
            structure = Structure.from_file(path.with_name("aflow.cif"), primitive=False)
        except (ValueError, KeyError, TypeError, IndexError):
            reasons["cif"] += 1
            continue
        record = describe(structure, info)
        if isinstance(record, str):
            reasons[record] += 1
            continue
        models.append(record)
        counts[record["family"] + str(info["number_of_species"])] += 1
    if not models or len({v["identifier"] for v in models}) != len(models):
        raise ValueError("empty or duplicate prototype set")
    summary = dict(
        source=SOURCE,
        edition=EDITION,
        parts=parts,
        skipped=reasons,
        eligible=len(models),
        counts=counts,
    )
    data = json.dumps(dict(summary=summary, models=models), separators=(",", ":"), allow_nan=False)
    with output.open("x") as f:
        f.write(data)
    print(summary, hashlib.sha256(data.encode()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    extract(args.root, args.output)
