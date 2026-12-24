"""Stage licensed alternative Materials Project calculations for residual retrieval."""

import hashlib
import json
import struct
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

from pxrd.expand import mp_relax as source
from pxrd.expand.import_db import pymatgen_record
from pxrd.expand.survey import signature
from pxrd.library import SYMBOL, eligible

MP_SUMMARY = "c8cf7e6006bd1506ea08692828102cf6c4d1deb340c4962a3b29b61bcdce86cb"


def summary_signatures(file):
    with file.open("rb") as f:
        if hashlib.file_digest(f, "sha256").hexdigest() != MP_SUMMARY:
            raise ValueError("expected the frozen MP summary shard")
        f.seek(0)
        values = set()
        count = 0
        while prefix := f.read(18):
            if len(prefix) != 18:
                raise ValueError("incomplete line header")
            values.add(prefix[:16])
            count += 1
            f.seek(struct.unpack("<H", prefix[16:])[0] * 6, 1)
        if count != 104259 or f.tell() != file.stat().st_size:
            raise ValueError("incomplete summary shard")
    return values


def select(rows, counts):
    for row in rows:
        counts["surveyed"] += 1
        if row.get("deprecated") is not False:
            counts["deprecated"] += 1
            continue
        if (row.get("builder_meta") or {}).get("license") != "BY-C":
            counts["other_license"] += 1
            continue
        counts["current_by_c"] += 1
        entries = row.get("entries") or {}
        for kind in source.KINDS:
            item = entries.get(kind)
            if not item or not item.get("structure"):
                continue
            counts["entry_" + kind] += 1
            yield kind, row["material_id"], item["structure"]


def candidates(rows, counts, allowed, summary, new):
    for kind, material, s in select(rows, counts):
        _, numbers, xyz, cell, _ = pymatgen_record(material, s)
        if not numbers or 0 in numbers:
            counts["disordered"] += 1
            continue
        if not eligible(allowed, {SYMBOL[i] for i in numbers}):
            counts["entry_elements"] += 1
            continue
        a = np.asarray(cell, dtype="<f8")
        x = np.asarray(xyz, dtype="<f8")
        if (
            a.shape != (3, 3)
            or x.shape != (len(numbers), 3)
            or not np.isfinite(x).all()
            or not np.isfinite(a).all()
            or abs(np.linalg.det(a)) < 1e-6
        ):
            raise ValueError("invalid alternate coordinates")
        volume = s["lattice"]["volume"]
        if volume is None or not np.isclose(abs(np.linalg.det(a)), volume, rtol=2e-6):
            raise ValueError("changed cell volume")
        counts["entry_eligible"] += 1
        key = signature(bytes(numbers), (x % 1).tobytes(), a.tobytes())
        if key in summary:
            counts["in_summary"] += 1
            continue
        if key in new:
            counts["repeated"] += 1
            continue
        new.add(key)
        counts["kept_" + kind] += 1
        yield material + "-" + kind, numbers, x, a, False


def stream(counts, allowed):
    expected = json.loads(source.HASHES.read_bytes())
    if len(expected) != len(source.LAYOUT):
        raise ValueError("unregistered column projection")
    summary = summary_signatures(Path("staging/mp26c.lines"))
    new = set()
    for i, entry in enumerate(expected):
        file = source.path(i)
        if source.digest(file, i) != entry:
            raise ValueError("changed projected data")
        archive = pq.ParquetFile(file)
        for batch in archive.iter_batches(512, columns=source.COLUMNS, use_threads=False):
            yield from candidates(batch.to_pylist(), counts, allowed, summary, new)
        print("part", i, "surveyed", counts["surveyed"], "new", len(new), flush=True)
    expected_counts = Counter(
        surveyed=280159, deprecated=8834, current_by_c=154377, other_license=116948
    )
    if any(counts[k] != v for k, v in expected_counts.items()):
        raise ValueError("summary and materials releases disagree on licensing or availability")
    if counts["entry_eligible"] != len(new) + counts["repeated"] + counts["in_summary"]:
        raise ValueError("incomplete alternate accounting")
