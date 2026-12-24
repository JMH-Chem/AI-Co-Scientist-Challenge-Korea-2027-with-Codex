"""Compare a 100-record OQMD OPTIMADE sample to the local OQMD archive.

The lookups use public entry IDs only. No challenge inputs are required.
"""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import h5py
import numpy as np
import pyarrow.parquet as pq
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure

from pxrd.expand.download import ROOT, SOURCES, download
from pxrd.expand.historical import reason

SAMPLE = "cb5c101b5258def5071637681cb5dc6fe56243f7a68b400ddc0637b57ea48b24"


def snapshot(data):
    canonical = json.dumps(data, sort_keys=True, separators=(",", ":")).encode()
    if len(data) != 100 or hashlib.sha256(canonical).hexdigest() != SAMPLE:
        raise ValueError("the public API page has changed")
    rows = {r["attributes"]["_oqmd_entry_id"]: r["attributes"] for r in data}
    if len(rows) != len(data):
        raise ValueError("ambiguous public IDs")
    return rows


def compare(path):
    rows = snapshot(json.loads(path.read_bytes())["data"])
    ROOT.mkdir(exist_ok=True)
    for name in ("all_index.parquet", "all.hdf5"):
        download((name, SOURCES[name]))
    idx = pq.read_table(ROOT / "all_index.parquet", columns=["entry_id", "calculation_id"])
    ids = idx["entry_id"].to_numpy()
    indices = np.flatnonzero(np.isin(ids, list(rows)))
    if len(indices) != len(set(ids[indices])):
        raise ValueError("multiple static rows per public ID")
    matcher = StructureMatcher()
    counts = Counter(sample=len(rows), absent=len(rows) - len(indices))
    with h5py.File(ROOT / "all.hdf5") as db:
        if len(db["ptr"]) != len(ids):
            raise ValueError("archive and public index disagree")
        for i in indices:
            entry = rows[ids[i]]
            lo = db["ptr"][i]
            part = slice(lo, lo + db["num_atoms"][i])
            left = Structure(db["lattice"][i], db["z"][part].astype(int).tolist(), db["x"][part])
            right = Structure(
                entry["lattice_vectors"],
                entry["species_at_sites"],
                entry["cartesian_site_positions"],
                coords_are_cartesian=True,
            )
            counts["different_calculation"] += int(
                idx["calculation_id"][i].as_py() != entry["_oqmd_calculation_id"]
            )
            category = reason(
                right.atomic_numbers,
                right.lattice.matrix,
                (left.atomic_numbers, left.lattice.matrix),
            )
            counts[category] += 1
            counts["match" if matcher.fit(left, right) else "different"] += 1
    return counts


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("page", type=Path)
    print(json.dumps(compare(p.parse_args().page)))
