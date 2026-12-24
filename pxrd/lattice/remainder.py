"""Audit two small, separate sets of AFLOW data after the frozen N import.

Only public records without a valid OPTIMADE archive and the preselected
orphan calculations are queried. Neither collection changes N or H.
"""

import argparse
import hashlib
import json
import sqlite3
from pathlib import Path

import numpy as np

from pxrd.lattice.acquire import download, iterate, stage
from pxrd.lattice.public import basis
from pxrd.lattice.surrogate import atoms, shortlist


def difference(catalogue, selected):
    db = sqlite3.connect(f"file:{catalogue}?mode=ro&immutable=1", uri=True)
    have = {key.encode() for (key,) in db.execute("select label from parts")}
    db.close()
    if not have or not have <= selected:
        raise ValueError("the original import does not match this public selection")
    stats = json.loads(catalogue.with_suffix(".json").read_text())
    if len(have) != stats["eligible"] or len(selected - have) != stats.get("unsupported", 0):
        raise ValueError("cannot reconcile usable and unavailable public entries")
    return sorted(key.decode() for key in selected - have)


def check(path, data, expected):
    db = sqlite3.connect(f"file:{path}?mode=ro&immutable=1", uri=True)
    idx = {v.encode() for v in expected}
    positions = {v.decode(): k for k, v in enumerate(data["id"]) if v in idx}
    if len(positions) != len(idx):
        raise ValueError("missing public metadata")
    for label, z, cell in db.execute("select label,z,lat from parts"):
        row = data[positions[label]]
        if sorted(z) != sorted(atoms(row).tolist()):
            raise ValueError("wrong archival composition")
        old = basis(row["lengths_angles"][None])[0]
        new = np.frombuffer(cell, "<f8").reshape(3, 3)
        if not np.allclose(old @ old.T, new @ new.T, rtol=1e-6, atol=1e-6):
            raise ValueError("archived cell changed")
    db.close()


def main(a):
    if a.part == "stages":
        labels = json.loads(a.orphans.read_text())
        if not labels or set(labels.values()) - {"static", "bands", "relax1"}:
            raise ValueError("expected missing second-relaxation folders only")
        ids = sorted(labels)
        download(a.cache, ids, batch_size=48)
        stage(a.cache, ids, a.inputs, "nomad_stages", stages=labels)
    else:
        if not a.folders or not a.profiles or not a.metadata:
            raise ValueError("public N selection and metadata required")
        keys = shortlist(a.folders, *a.profiles, expected=a.expected)
        ids = difference(a.catalogue, keys)
        print(
            "unsupported", len(ids), hashlib.sha256("\n".join(ids).encode()).hexdigest(), flush=True
        )
        if not ids:
            return
        download(a.cache, ids, batch_size=48, original=True)
        received = set(ids)
        found = set()
        fields = 0
        for row in iterate(a.cache):
            if row["entry_id"] not in received:
                continue
            found.add(row["entry_id"])
            fields += int("results" in row["archive"])
            if row["archive"]["metadata"]["mainfile"].split("/")[-1].split(".")[:3] != [
                "vasprun",
                "xml",
                "relax2",
            ]:
                raise ValueError("wrong stage for the archived coordinates")
        if found != received:
            raise ValueError("missing recovery records")
        if not fields:
            print("archive has no results for these IDs, skip nomad_original")
            return
        stage(a.cache, ids, a.inputs, "nomad_original", original=True)
        check(Path("staging/nomad_original.db"), np.load(a.metadata, mmap_mode="r"), ids)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("part", choices=["stages", "original"])
    p.add_argument("cache", type=Path)
    p.add_argument("--inputs", type=Path, default=Path("pxrd-challenge/inputs"))
    p.add_argument("--catalogue", type=Path, default=Path("staging/nomad_final.db"))
    p.add_argument("--orphans", type=Path, default=Path("nomad/alternatives.json"))
    p.add_argument("--metadata", type=Path)
    p.add_argument("--folders", nargs="+", type=Path)
    p.add_argument("--profiles", nargs=2, type=Path)
    p.add_argument("--expected")
    main(p.parse_args())
