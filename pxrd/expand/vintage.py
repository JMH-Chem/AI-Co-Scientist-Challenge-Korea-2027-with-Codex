"""Probe three Alexandria releases against the 3,983,209-cell public bank.

Read only pinned public PBE files, the public bank, and the observation
element lists. Test signature differences against the same public material,
never against a challenge reference.
"""

import argparse
import bz2
import hashlib
import json
import re
import subprocess
from collections import Counter
from pathlib import Path

import numpy as np
import pxrd_cpu
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure

from pxrd.expand.import_db import pymatgen_record
from pxrd.library import SYMBOL, connect, masks
from pxrd.refit.lines import inputs


def membership(db):
    output = {}
    for table in ("systems", "aliases"):
        for key, i in db.execute(
            f"select label,id from {table} where (source glob 'alex*' or source glob 'pbe*') "
            "and label glob 'agm*' and cast(substr(label,4) as integer)%97=0"
        ):
            if key in output and output[key] != i - 1:
                raise ValueError("ambiguous Alexandria material")
            output[key] = i - 1
    return output


def entries(path):
    # Fixed headers are checked for the pinned versions only. Sample before
    # parsing the large payloads of energies and unrelated descriptors.
    header = b'{"@module": "pymatgen.entries.computed_entries", "@class": "ComputedStructureEntry"'
    prefix = b'{"entries": [' + header
    with bz2.open(path, "rb") as stream:
        if stream.read(len(prefix)) != prefix:
            raise ValueError("unexpected release header")
        prev = b""
        while chunk := stream.read(2**22):
            *parts, prev = (prev + chunk).split(b", " + header)
            for p in parts:
                yield header + p
        if not prev:
            raise ValueError("truncated release")
        yield header + prev


def cell(record):
    z, f, c = record
    return Structure(
        np.frombuffer(c, "<f8").reshape(3, 3), list(z), np.frombuffer(f, "<f8").reshape(-1, 3)
    )


def check(path, db, known, allowed):
    matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)
    totals = Counter()
    for blob in entries(path):
        totals["records"] += 1
        tag = b'"mat_id": "agm'
        pos = blob.index(tag) + len(tag)
        if int(blob[pos : blob.index(b'"', pos)]) % 97:
            continue
        totals["sample"] += 1
        data, _ = json.JSONDecoder().raw_decode(blob.decode())
        label, z, f, lat, _ = pymatgen_record(data["data"]["mat_id"], data["structure"])
        if not z or 0 in z:
            continue
        mask = -1
        for number in set(z):
            mask &= allowed[SYMBOL[number]]
        if not mask:
            continue
        totals["eligible"] += 1
        if label not in known:
            totals["absent"] += 1
            continue
        earlier = (
            bytes(z),
            (np.asarray(f, dtype="<f8") % 1).tobytes(),
            np.asarray(lat, dtype="<f8").tobytes(),
        )
        stored = inputs(db, known[label])
        if pxrd_cpu.canonical(*earlier) == pxrd_cpu.canonical(*stored):
            totals["same_signature"] += 1
        else:
            a, b = cell(earlier), cell(stored)
            totals["volume_changed"] += int(
                abs((a.volume / len(a)) / (b.volume / len(b)) - 1) > 1e-4
            )
            totals["other_match" if matcher.fit(a, b) else "different"] += 1
    if totals["records"] != 100000:
        raise ValueError("unexpected shard size")
    return totals


def public_url(filename):
    match = re.fullmatch(
        r"(2023\.12\.29|2024\.12\.15|2025\.07\.02)(alexandria_[0-9]{3,5}\.json\.bz2)",
        filename,
    )
    if not match:
        raise ValueError("invalid public snapshot")
    return f"https://alexandria.icams.rub.de/data/pbe/{match[1]}/{match[2]}"


def main(folder, download=False):
    if download:
        folder.mkdir(exist_ok=True, parents=True)
    db = connect()
    try:
        if db.execute("select count(*) from systems").fetchone() != (3983209,):
            raise ValueError("expected the original catalogue")
        known = membership(db)
        allowed = masks(
            [
                row["elements"]
                for row in json.loads(Path("pxrd-challenge/inputs/samples.json").read_bytes())
            ]
        )
        for line in Path(__file__).with_suffix(".sha256").read_text().splitlines():
            prior, filename = line.split()
            path = folder / filename
            if download and not path.exists():
                temp = path.with_suffix(".part")
                subprocess.run(
                    ["curl", "-fsSL", "--retry", "3", "-o", str(temp), public_url(filename)],
                    check=True,
                )
                with temp.open("rb") as f:
                    if hashlib.file_digest(f, "sha256").hexdigest() != prior:
                        raise ValueError("download differs from frozen snapshot")
                temp.replace(path)
            with path.open("rb") as f:
                if hashlib.file_digest(f, "sha256").hexdigest() != prior:
                    raise ValueError("file differs from frozen snapshot")
            print(filename, json.dumps(check(path, db, known, allowed)), flush=True)
    finally:
        db.close()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--download", action="store_true")
    args = p.parse_args()
    main(args.folder, args.download)
