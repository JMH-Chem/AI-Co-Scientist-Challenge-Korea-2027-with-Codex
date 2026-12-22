"""Deterministic union with a source crosswalk and signatures independent of the validation labels."""

import argparse
import json
import math
import sqlite3
import struct
import time
from collections import Counter
from pathlib import Path

import numpy as np

from pxrd.expand.supplement import SHARDS

ORDER = [
    "mp500",
    *[f"alex{i:02d}" for i in range(30)],
    "mp23",
    "mp",
    "oqmd",
    "aflow",
    "jarvis",
    "wbm",
    *SHARDS,
]


def reduced(z):
    counts = Counter(z)
    g = math.gcd(*counts.values())
    return bytes(i for i in sorted(counts) for _ in range(counts[i] // g))


def merge(wait=False):
    stage = Path("staging")
    start = time.monotonic()
    if Path("expanded.db").exists() or Path("union.partial").exists():
        raise FileExistsError("Use a clean working directory for a new union")
    db = sqlite3.connect("union.partial")
    db.executescript("""
    pragma synchronous=off;
    pragma journal_mode=off;
    pragma temp_store=memory;
    pragma cache_size=-131072;
    create table systems(id integer primary key, source text, label text, numbers blob,
                         positions blob, cell blob, formula blob);
    create table aliases(id integer, source text, label text);
    """)
    index = {}
    chem = {}
    reports = {}
    with (
        open("sparse.bin", "wb", buffering=2**20) as dst,
        open("spans.bin", "wb", buffering=2**20) as spans,
    ):
        for name in ORDER:
            src = stage / (name + ".lines")
            while wait and not src.is_file():
                time.sleep(3)
            stats = Counter(json.loads(src.with_suffix(".json").read_text()))
            parts = sqlite3.connect(
                "file:" + str(src.with_suffix(".db")) + "?mode=ro&immutable=1", uri=True
            )
            with src.open("rb", buffering=2**20) as f:
                for label, z, frac, cell in parts.execute(
                    "select label,z,frac,lat from parts order by rowid"
                ):
                    sig = f.read(16)
                    (count,) = struct.unpack("<H", f.read(2))
                    peaks = f.read(count * 6)
                    assert len(peaks) == count * 6
                    if sig in index:
                        db.execute("insert into aliases values (?,?,?)", (index[sig], name, label))
                        stats["duplicates"] += 1
                        continue
                    key = len(index) + 1
                    index[sig] = key
                    idx = chem.setdefault(bytes(sorted(set(z))), len(chem))
                    spans.write(struct.pack("<qii", dst.tell(), count, idx))
                    dst.write(peaks)
                    xyz = np.frombuffer(frac, "<f8").reshape(-1, 3) @ np.frombuffer(
                        cell, "<f8"
                    ).reshape(3, 3)
                    nums = np.frombuffer(z, "u1").astype("<i4").tobytes()
                    db.execute(
                        "insert into systems values (?,?,?,?,?,?,?)",
                        (key, name, label, nums, xyz.tobytes(), cell, reduced(z)),
                    )
                    stats["kept"] += 1
                    if not count:
                        stats["no_peaks"] += 1
                assert not f.read(1)
            parts.close()
            assert stats["kept"] + stats["duplicates"] == stats["eligible"]
            db.commit()
            reports[name] = dict(stats)
            Path("source_stats.json").write_text(json.dumps(reports, indent=2))
            print(name, len(index), dict(stats), round(time.monotonic() - start, 1), flush=True)
    index.clear()
    Path("chemistry.json").write_text(json.dumps([list(k) for k in chem]))
    db.execute("create index by_formula on systems(formula)")
    db.commit()
    db.close()
    Path("union.partial").replace("expanded.db")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--wait", action="store_true")
    merge(p.parse_args().wait)
