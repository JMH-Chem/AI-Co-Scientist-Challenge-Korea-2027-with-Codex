"""Check an extended public bank and all unchanged prefix data."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

from pxrd.expand import layer, segments
from pxrd.expand.append import checked_files
from pxrd.expand.sparse import INDEX


def require(ok, message):
    if not ok:
        raise ValueError(message)


def digest(path):
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def prefix(old, new):
    with old.open("rb") as src, new.open("rb") as dst:
        while data := src.read(2**20):
            require(dst.read(len(data)) == data, f"prefix mismatch: {old}")


def index(path, n, stick_size, chemistry):
    require(path.stat().st_size == INDEX.itemsize * n, "unexpected index length")
    data = np.memmap(path, mode="r", dtype=INDEX)
    offsets, counts = data["offset"], data["size"].astype("i8")
    require(offsets[0] == 0 and np.all(counts >= 0), "invalid spans")
    require((np.diff(offsets) == 6 * counts[:-1]).all(), "gaps in diffraction lines")
    require(int(6 * counts.sum()) == stick_size, "unindexed data")
    require(len(chemistry) == len(set(map(tuple, chemistry))), "repeated element sets")
    require(
        data["group"].min() == 0 and data["group"].max() + 1 == len(chemistry),
        "incorrect chemistry index",
    )
    return int(counts.sum())


def inspect(folder, base=None):
    hashes = {name: digest(folder / name) for name in checked_files(folder)}
    parts = segments.paths(folder)
    total_bytes = segments.size(parts)
    line_digest = hashes.get("sparse.bin") or segments.logical_digest(parts)
    manifest = (folder / "union.sha256").read_text().splitlines()
    require(len(manifest) == len(hashes), "invalid hash manifest")
    require({f"{v}  {k}" for k, v in hashes.items()} == set(manifest), "digest mismatch")
    db = layer.open_bank(folder)
    try:
        require(db.execute("pragma quick_check").fetchall() == [("ok",)], "invalid SQLite file")
        n, lo, hi = db.execute("select count(*),min(id),max(id) from systems").fetchone()
        require(lo == 1 and n == hi, "non-contiguous IDs")
        if layer.layered(db):
            require(
                db.execute("pragma prefix.quick_check").fetchall() == [("ok",)], "invalid prefix"
            )
            size, first, last = db.execute(
                "select count(*),min(id),max(id) from prefix.systems"
            ).fetchone()
            low = db.execute("select min(id) from main.systems").fetchone()[0]
            require(first == 1 and size == last, "non-contiguous prefix")
            require(low is None or low == size + 1, "overlapping or incomplete suffix")
        groups = {
            src: (count, start, end)
            for src, count, start, end in db.execute(
                "select source,count(*),min(id),max(id) from systems group by source"
            )
        }
        aliases = dict(db.execute("select source,count(*) from aliases group by source"))
        require(
            db.execute(
                "select count(*) from aliases where id is null or id<1 or id>?", (n,)
            ).fetchone()[0]
            == 0,
            "dangling aliases",
        )
        stats = json.loads((folder / "source_stats.json").read_bytes())
        last_id = 0
        for source, raw in stats.items():
            s = Counter(raw)
            require(s["kept"] + s["duplicates"] == s["eligible"], "source row counts")
            if s["kept"]:
                require(
                    groups[source] == (s["kept"], last_id + 1, last_id + s["kept"]),
                    f"incorrect source prefix for {source}",
                )
            require(aliases.get(source, 0) == s["duplicates"], f"alias count for {source}")
            last_id += s["kept"]
        require(last_id == n and not aliases.keys() - stats.keys(), "unreported source")
        chemistry = json.loads((folder / "chemistry.json").read_bytes())
        peaks = index(folder / "spans.bin", n, total_bytes, chemistry)
        if base is not None:
            old = json.loads((base / "source_stats.json").read_bytes())
            require(list(stats.items())[: len(old)] == list(old.items()), "changed source order")
            frozen = sum(s.get("kept", 0) for s in old.values())
            old_chem = json.loads((base / "chemistry.json").read_bytes())
            require(chemistry[: len(old_chem)] == old_chem, "changed chemistry codes")
            prefix(base / "spans.bin", folder / "spans.bin")
            old_parts = segments.paths(base)
            if len(parts) == len(old_parts) == 1:
                prefix(old_parts[0], parts[0])
            else:
                require(
                    segments.logical_digest(old_parts)
                    == segments.logical_digest(parts, segments.size(old_parts)),
                    "diffraction prefix mismatch",
                )
            if layer.layered(db):
                require(size == frozen, "incorrect prefix size")
                require(
                    digest(base / "expanded.db") == hashes[layer.BASE_FILE], "wrong SQLite prefix"
                )
            else:
                db.execute(
                    "attach database ? as before",
                    ((base / "expanded.db").absolute().as_uri() + "?mode=ro&immutable=1",),
                )
                require(
                    db.execute("select count(*) from before.systems").fetchone()[0] == frozen,
                    "incorrect base database size",
                )
                mismatch = db.execute(
                    """select a.id from before.systems a join main.systems b using(id)
                       where a.source is not b.source or a.label is not b.label
                       or a.numbers is not b.numbers or a.positions is not b.positions
                       or a.cell is not b.cell or a.formula is not b.formula limit 1"""
                ).fetchone()
                require(mismatch is None, "a prior public structure changed")
                previous = db.execute(
                    """select a.id from before.aliases a left join main.aliases b on a.rowid=b.rowid
                       where a.id is not b.id or a.source is not b.source or a.label is not b.label
                       limit 1"""
                ).fetchone()
                require(previous is None, "a prior alias changed")
    finally:
        db.close()
    return {
        "rows": n,
        "aliases": sum(aliases.values()),
        "lines": peaks,
        "element_sets": len(chemistry),
        "sources": len(stats),
        "prefix_rows": frozen if base else None,
        "sha256": hashes,
        "logical_lines_sha256": line_digest,
    }


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--base", type=Path)
    args = parser.parse_args()
    print(json.dumps(inspect(args.folder, args.base), indent=2))
