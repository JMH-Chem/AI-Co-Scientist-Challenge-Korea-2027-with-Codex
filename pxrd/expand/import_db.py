"""Read bulk structure releases. Only the input element sets are used as a filter."""

import argparse
import bz2
import gzip
import json
import sqlite3
import time
import zipfile
from collections import Counter
from pathlib import Path

import h5py
import ijson
import numpy as np
import orjson
import pyarrow.parquet as pq

from pxrd.library import SYMBOL, masks

RAW = Path("raw")
Z = {s: i for i, s in enumerate(SYMBOL)}
SYMBOLS = np.array(SYMBOL)
SOURCES = ["mp500", "mp", "mp23", "oqmd", "aflow", "jarvis", "wbm"] + [
    f"alex{i:02d}" for i in range(30)
]


def jarvis_rows(stream, name):
    # The JARVIS export contains nonstandard NaN tokens in some unused descriptors.
    # These frozen exports use a fixed first key and separators between records.
    start = b'{"jid":' if name in ("jarvis", "jarvis25") else b'{"id":'
    delimiter = b", " + start
    assert stream.read(1) == b"["
    buf = b""
    while block := stream.read(2**21):
        parts = (buf + block).split(delimiter)
        buf = parts.pop()
        if parts:
            buf = start + buf
        for j, row in enumerate(parts):
            data = row if j == 0 else start + row
            try:
                yield orjson.loads(data)
            except ValueError:
                yield json.loads(data)
    yield json.loads(buf.rstrip()[:-1])


def alternatives(name):
    """Keep alternate functionals and low-dimensional archives separate from bulk PBE."""
    from pxrd.expand.download import download

    kind, parts = {
        "alex_ps": ("ps", 5),
        "alex_scan": ("scan", 5),
        "alex_1d": ("1d", 1),
        "alex_2d": ("2d", 2),
    }[name]
    additional = json.loads(Path(__file__).with_name("additions.json").read_text())
    for part in range(parts):
        key = f"alexandria_{kind}_{part:03d}.json.bz2"
        download((key, additional[key]))
        with bz2.open(RAW / key, "rb") as stream:
            for entry in ijson.items(stream, "entries.item", use_float=True):
                yield pymatgen_record(entry["data"]["mat_id"], entry["structure"])


def mp_summary(rows, counts):
    """Retain current, individually BY-C marked entries in the public MP export."""
    for row in rows:
        counts["surveyed"] += 1
        if row["deprecated"] is not False:
            counts["deprecated"] += 1
            continue
        if (row.get("builder_meta") or {}).get("license") != "BY-C":
            counts["other_license"] += 1
            continue
        yield pymatgen_record(row["material_id"], row["structure"])


def current_mp(counts):
    from pxrd.expand.download import download

    name = "mp2026-09-28.parquet"
    sources = json.loads(Path(__file__).with_name("additions.json").read_text())
    download((name, sources[name]))
    columns = [
        "material_id",
        "deprecated",
        "builder_meta.license",
        "structure.lattice.matrix",
        "structure.sites.list.element.species.list.element.element",
        "structure.sites.list.element.species.list.element.occu",
        "structure.sites.list.element.abc",
    ]
    data = pq.ParquetFile(RAW / name)
    for batch in data.iter_batches(2048, columns=columns, use_threads=False):
        yield from mp_summary(batch.to_pylist(), counts)


def stream(name, counts, table=None):
    if name == "mp25c":
        from pxrd.expand.mp_history import stream as history_rows

        yield from history_rows(counts, table)
        return
    if name == "mp_relax":
        from pxrd.expand.alternates import stream as alternate_rows

        yield from alternate_rows(counts, table)
        return
    if name.startswith("mc3d_"):
        from pxrd.expand.mc3d import rows

        yield from rows(name, counts)
        return
    if name == "gnome":
        from pxrd.expand.gnome import rows

        yield from rows(counts, table)
        return
    if name == "cod_exp":
        from pxrd.expand.experimental import ordered

        yield from ordered(Path("cod/chosen"), counts)
        return
    if name == "oqmd21":
        from pxrd.expand.historical import history

        yield from history(counts, table)
        return
    if name == "mp26c":
        yield from current_mp(counts)
        return
    if name in ("alex_ps", "alex_scan", "alex_1d", "alex_2d"):
        yield from alternatives(name)
        return
    if name.startswith("pbe"):
        from pxrd.expand.supplement import official

        yield from official(int(name[3:]), counts)
        return
    if name == "mp500":
        db = sqlite3.connect("file:MP500.db?mode=ro&immutable=1", uri=True)
        for key, nums, pos, cell in db.execute(
            "select id,numbers,positions,cell from systems order by id"
        ):
            yield (
                str(key),
                np.frombuffer(nums, "<i4").tolist(),
                np.frombuffer(pos, "<f8").reshape(-1, 3),
                np.frombuffer(cell, "<f8").reshape(3, 3),
                True,
            )
        return
    if name == "oqmd":
        ids = pq.read_table(RAW / "all_index.parquet", columns=["entry_id"])["entry_id"].to_numpy()
        with h5py.File(RAW / "all.hdf5", "r") as f:
            z, x, lat = f["z"][:], f["x"][:], f["lattice"][:]
            assert len(ids) == len(lat) == len(f["ptr"])
            for key, start, n, cell in zip(ids, f["ptr"][:], f["num_atoms"][:], lat):
                yield str(key), z[start : start + n].tolist(), x[start : start + n], cell, False
        return
    if name == "jarvis25":
        from pxrd.expand.download import download

        sources = json.loads(Path(__file__).with_name("additions.json").read_text())
        download(("jarvis25.zip", sources["jarvis25.zip"]))
    if name in ("jarvis", "jarvis25", "aflow", "aflow1"):
        with zipfile.ZipFile(RAW / (name + ".zip")) as archive:
            with archive.open(archive.namelist()[0]) as f:
                for row in jarvis_rows(f, name):
                    a = row["atoms"]
                    yield (
                        row.get("jid", row.get("auid")),
                        [Z.get(s.strip(), 0) for s in a["elements"]],
                        a["coords"],
                        a["lattice_mat"],
                        a["cartesian"],
                    )
        return
    if name in ("mp23", "wbm"):
        op, column = (
            (gzip.open, "entry") if name == "mp23" else (bz2.open, "computed_structure_entry")
        )
        with op(RAW / (name + ".data"), "rb") as f:
            ids = {}
            for k, v in ijson.kvitems(f, "material_id", use_float=True):
                ids[k] = v
        with op(RAW / (name + ".data"), "rb") as f:
            for k, v in ijson.kvitems(f, column, use_float=True):
                yield pymatgen_record(ids[k], v["structure"])
        return
    n = 30 if name.startswith("alex") else 6
    for part in [int(name[4:])] if n == 30 else range(6):
        path = RAW / f"train-{part:05d}-of-{n:05d}.parquet"
        for batch in pq.ParquetFile(path).iter_batches(4096, columns=["material_id", "structure"]):
            for key, rec in zip(batch[0].to_pylist(), batch[1].to_pylist()):
                yield pymatgen_record(key, orjson.loads(rec))


def pymatgen_record(key, rec):
    sites = rec["sites"]
    nums = [
        Z.get(s["species"][0]["element"], 0)
        if len(s["species"]) == 1 and s["species"][0].get("occu", 1) == 1
        else 0
        for s in sites
    ]
    return key, nums, [s["abc"] for s in sites], rec["lattice"]["matrix"], False


def collect(name):
    root = Path("staging")
    root.mkdir(exist_ok=True)
    path = root / (name + ".db")
    if path.exists():
        return
    table = masks(
        [r["elements"] for r in json.loads(Path("pxrd-challenge/inputs/samples.json").read_text())]
    )
    keys = [table[s] for s in SYMBOL]
    start = time.monotonic()
    db = sqlite3.connect(":memory:")
    db.execute("create table parts(label text, z blob, frac blob, lat blob)")
    counts = Counter()
    for label, nums, xyz, cell, cart in stream(name, counts, table):
        counts["rows"] += 1
        if not nums or 0 in nums:
            counts["unsupported"] += 1
            continue
        mask = -1
        for i in set(nums):
            mask &= keys[i]
            if not mask:
                break
        if not mask:
            counts["elements"] += 1
            continue
        a = np.asarray(cell, dtype="<f8")
        x = np.asarray(xyz, dtype="<f8")
        if not (
            a.shape == (3, 3)
            and x.shape == (len(nums), 3)
            and np.isfinite(a).all()
            and np.isfinite(x).all()
            and abs(np.linalg.det(a)) > 1.0e-6
        ):
            counts["invalid"] += 1
            continue
        frac = x @ np.linalg.inv(a) if cart else x
        db.execute(
            "insert into parts values (?,?,?,?)",
            (str(label), bytes(nums), (frac % 1).tobytes(), a.tobytes()),
        )
        counts["eligible"] += 1
    assert counts["rows"] > 0
    db.commit()
    temp = path.with_suffix(".part")
    with sqlite3.connect(temp) as dest:
        db.backup(dest)
    db.close()
    path.with_suffix(".json").write_text(json.dumps(counts))
    temp.replace(path)
    print(name, dict(counts), round(time.monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("sources", nargs="*", default=SOURCES)
    args = parser.parse_args()
    for src in args.sources:
        collect(src)
