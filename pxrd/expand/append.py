"""Append precomputed public shards to a new directory without renumbering the base."""

import argparse
import hashlib
import json
import shutil
import sqlite3
import struct
import time
from collections import Counter
from pathlib import Path

import numpy as np
import pxrd_cpu

from pxrd.expand import layer, segments
from pxrd.expand.merge import reduced
from pxrd.library import decode

FILES = ("expanded.db", "spans.bin", "sparse.bin", "chemistry.json", "source_stats.json")


def checked_files(directory):
    prefix = (layer.BASE_FILE,) if (directory / layer.BASE_FILE).is_file() else ()
    return (*FILES[:2], *prefix, *(v.name for v in segments.paths(directory)), *FILES[3:])


def readonly(path):
    return sqlite3.connect(f"file:{path}?mode=ro&immutable=1", uri=True)


def overlap(db, formulas):
    """Only equal reduced compositions can have identical decorated-cell signatures."""
    keys = {}
    for i, formula, *record in db.execute(
        "select id,formula,numbers,positions,cell from systems order by id"
    ):
        if formula not in formulas:
            continue
        z, xyz, cell = decode(record)
        f = (xyz @ np.linalg.inv(cell)) % 1
        raw = pxrd_cpu.canonical(z.astype("u1").tobytes(), f.tobytes(), record[-1])
        keys.setdefault(hashlib.blake2b(raw, digest_size=16).digest(), i)
    return keys


def add(db, bins, spans, chem, path, name, prefix_bytes=0):
    stats = Counter(json.loads(path.with_suffix(".json").read_text()))
    # An input archive can already have removed duplicates. Its count is
    # distinct from aliases discovered while joining this particular bank.
    for key in ("kept", "duplicates", "no_peaks"):
        if key in stats:
            if "upstream_" + key in stats:
                raise ValueError("ambiguous preprocessing counts")
            stats["upstream_" + key] = stats.pop(key)
    parts = readonly(path.with_suffix(".db"))
    signatures = overlap(db, {reduced(z) for (z,) in parts.execute("select z from parts")})
    key, size = db.execute("select max(id),count(*) from systems").fetchone()
    if key != size or spans.tell() != 16 * size:
        raise ValueError("invalid base offsets")
    with path.with_suffix(".lines").open("rb", buffering=2**20) as src:
        for label, z, frac, cell in parts.execute(
            "select label,z,frac,lat from parts order by rowid"
        ):
            signature = src.read(16)
            (count,) = struct.unpack("<H", src.read(2))
            peaks = src.read(count * 6)
            if len(peaks) != count * 6:
                raise ValueError("incomplete diffraction shard")
            if signature in signatures:
                db.execute(
                    "insert into main.aliases values (?,?,?)", (signatures[signature], name, label)
                )
                stats["duplicates"] += 1
                continue
            key += 1
            signatures[signature] = key
            group = chem.setdefault(bytes(sorted(set(z))), len(chem))
            spans.write(struct.pack("<qii", prefix_bytes + bins.tell(), count, group))
            bins.write(peaks)
            xyz = np.frombuffer(frac, "<f8").reshape(-1, 3) @ np.frombuffer(cell, "<f8").reshape(
                3, 3
            )
            nums = np.frombuffer(z, "u1").astype("<i4").tobytes()
            db.execute(
                "insert into main.systems values (?,?,?,?,?,?,?)",
                (key, name, label, nums, xyz.tobytes(), cell, reduced(z)),
            )
            stats["kept"] += 1
            if not count:
                stats["no_peaks"] += 1
        if src.read(1) or stats["kept"] + stats["duplicates"] != stats["eligible"]:
            raise ValueError("mismatched shard and statistics")
    parts.close()
    return dict(stats)


def extend(
    output, names, base=Path("."), stage=Path("staging"), *, share_lines=False, share_db=False
):
    """Finish in a private partial directory. Never update the old bank in place."""
    start = time.monotonic()
    if output.exists():
        raise FileExistsError(output)
    layer.require_flat(base)
    root = output.with_name(output.name + ".partial")
    root.mkdir()
    reports = json.loads((base / "source_stats.json").read_text())
    chem = {bytes(v): i for i, v in enumerate(json.loads((base / "chemistry.json").read_text()))}
    for name in FILES[int(share_db) : 2]:
        shutil.copyfile(base / name, root / name)
    lines, prefix_bytes = segments.prepare(base, root, share_lines)
    db = layer.create_suffix(root, base) if share_db else sqlite3.connect(root / "expanded.db")
    db.executescript("pragma journal_mode=off; pragma synchronous=off; pragma cache_size=-131072;")
    try:
        with (
            lines.open("ab", buffering=2**20) as bins,
            (root / "spans.bin").open("ab", buffering=2**20) as spans,
        ):
            for name in names:
                if name in reports:
                    raise ValueError(f"shard {name} already exists")
                reports[name] = add(db, bins, spans, chem, stage / name, name, prefix_bytes)
                db.commit()
                print(name, reports[name], round(time.monotonic() - start, 2), flush=True)
        if db.execute("pragma quick_check").fetchall() != [("ok",)]:
            raise RuntimeError("invalid database")
    finally:
        db.close()
    (root / "source_stats.json").write_text(json.dumps(reports, indent=2))
    (root / "chemistry.json").write_text(json.dumps([list(k) for k in chem]))
    with (root / "union.sha256").open("x") as log:
        for name in checked_files(root):
            with (root / name).open("rb") as handle:
                print(hashlib.file_digest(handle, "sha256").hexdigest(), name, sep="  ", file=log)
    root.rename(output)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    parser.add_argument("shards", nargs="+")
    parser.add_argument("--base", type=Path, default=Path("."))
    parser.add_argument(
        "--share-lines",
        action="store_true",
        help="use immutable links to preceding line files, materialize in RAM during retrieval",
    )
    parser.add_argument(
        "--share-db",
        action="store_true",
        help="store only the SQLite suffix, retaining an immutable link to a flat base",
    )
    args = parser.parse_args()
    extend(
        args.output,
        args.shards,
        base=args.base,
        share_lines=args.share_lines,
        share_db=args.share_db,
    )
