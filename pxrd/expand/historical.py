"""Recover earlier OQMD cells without indexing every rounding change again."""

import json
import zipfile
from pathlib import Path

import h5py
import ijson
import numpy as np
import pyarrow.parquet as pq

from pxrd.expand.download import ROOT, SOURCES, download
from pxrd.expand.merge import reduced
from pxrd.library import SYMBOL, eligible

NUMBERS = {s: i for i, s in enumerate(SYMBOL) if i}


def reason(z, cell, contemporary):
    if contemporary is None:
        return "old_id"
    numbers, lattice = contemporary
    if reduced(z) != reduced(numbers):
        return "old_ratio"
    volume = abs(np.linalg.det(cell) / np.linalg.det(lattice)) * len(numbers) / len(z)
    delta = abs(volume - 1)
    if delta > 1e-2:
        return "over_1_percent"
    if delta > 1e-3:
        return "over_0.1_percent"
    if delta > 1e-4:
        return "over_0.01_percent"
    return "near_volume"


def select(rows, lookup, table, counts):
    """Retain the first eligible entry per historical identifier, in file order."""
    seen = set()
    for row in rows:
        counts["surveyed"] += 1
        a = row["atoms"]
        names = {s.strip() for s in a["elements"]}
        if not names or not names.issubset(NUMBERS):
            counts["unresolved"] += 1
            continue
        if table is not None and not eligible(table, names):
            counts["other_elements"] += 1
            continue
        label = int(row["_oqmd_entry_id"])
        if label in seen:
            counts["repeated_ids"] += 1
            continue
        seen.add(label)
        z = [NUMBERS[s.strip()] for s in a["elements"]]
        cell = np.asarray(a["lattice_mat"], dtype="<f8")
        kind = reason(z, cell, lookup(label))
        counts[kind] += 1
        if kind != "near_volume":
            yield str(label), z, a["coords"], cell, a["cartesian"]


def history(counts, table):
    info = json.loads(Path(__file__).with_name("additions.json").read_text())
    download(("oqmd21.zip", info["oqmd21.zip"]))
    for src in ("all_index.parquet", "all.hdf5"):
        download((src, SOURCES[src]))
    ids = pq.read_table(ROOT / "all_index.parquet", columns=["entry_id"])["entry_id"].to_numpy()
    locations = {int(k): j for j, k in enumerate(ids)}
    with h5py.File(ROOT / "all.hdf5", "r") as f:
        z = f["z"][:].astype("u1")
        ptr = f["ptr"][:]
        n = f["num_atoms"][:]
        lat = f["lattice"][:].astype("<f8")
    if not len(ids) == len(lat) == len(ptr) == len(n):
        raise ValueError("incompatible OQMD files")

    def lookup(label):
        if label not in locations:
            return None
        i = locations[label]
        return z[ptr[i] : ptr[i] + n[i]].tobytes(), lat[i]

    with zipfile.ZipFile(ROOT / "oqmd21.zip") as archive, archive.open("all_oqmd.json") as f:
        yield from select(ijson.items(f, "item", use_float=True), lookup, table, counts)
