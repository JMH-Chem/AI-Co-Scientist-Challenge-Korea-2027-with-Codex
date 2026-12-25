"""Recover older OQMD cells from the pinned LeMat-Bulk release.

Read only structural columns. Use OQMD identifiers, ordered unit occupancies,
and the same chemical and volume exclusions as the separate NOMAD experiment.
"""

import argparse
import hashlib
import json
import re
import sqlite3
import time
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import orjson
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests

from pxrd.expand.archived import near, previously_available
from pxrd.expand.merge import reduced
from pxrd.lattice.public import Z
from pxrd.lattice.transfer import composition
from pxrd.library import eligible, masks

REVISION = "0dc17eea904b860ad7288141e9870f67f8e6bb2c"
SOURCE = "https://huggingface.co/datasets/LeMaterial/LeMat-Bulk/resolve/" + REVISION + "/"
CATALOG = json.loads(Path(__file__).with_suffix(".json").read_text())
COLUMNS = [
    "immutable_id",
    "elements",
    "chemical_formula_reduced",
    "nsites",
    "nperiodic_dimensions",
    "lattice_vectors",
    "cartesian_site_positions",
    "species_at_sites",
    "species",
]


def verify(path, key):
    spec = CATALOG[key]
    with path.open("rb") as f:
        if (
            path.stat().st_size != spec["size"]
            or hashlib.file_digest(f, "sha256").hexdigest() != spec["sha256"]
        ):
            raise ValueError("LeMat-Bulk file changed")


def download(root, key):
    path = root / "public.parquet"
    for exp in range(5):
        try:
            with requests.get(SOURCE + key, stream=True, timeout=(30, 150)) as r:
                r.raise_for_status()
                with path.open("wb") as out:
                    for block in r.iter_content(1 << 20):
                        out.write(block)
            verify(path, key)
            return path
        except requests.RequestException as err:
            if exp == 4:
                raise
            retry = err.response.headers.get("Retry-After", "") if err.response is not None else ""
            delay = max(5 * 2**exp, int(retry) if retry.isdigit() else 0)
            print("retry", key, exp + 1, delay, flush=True)
            time.sleep(delay)
    raise RuntimeError("download failed")


def atoms(data):
    n = data["nsites"]
    names = data["elements"]
    ordered = orjson.loads(data["species"])
    if (
        not n
        or not 1 <= n <= 120
        or data["nperiodic_dimensions"] != 3
        or not 1 <= len(names) <= 6
        or set(names) != set(data["species_at_sites"])
        or sorted(names) != sorted(s["name"] for s in ordered)
        or any(s["chemical_symbols"] != [s["name"]] or s["concentration"] != [1] for s in ordered)
    ):
        raise ValueError("missing, disordered or unsupported bulk structure")
    z = bytes(Z[t] for t in data["species_at_sites"])
    symbols, counts = composition(
        dict(
            chemical_formula_reduced=data["chemical_formula_reduced"],
            elements_exclusive=" ".join(names),
        ),
        n,
    )
    if len(z) != n or Counter(z) != dict(zip(symbols, counts, strict=True)):
        raise ValueError("composition does not match sites")
    return z


def cell(data, z, previous):
    matrix = np.asarray(data["lattice_vectors"], dtype="<f8")
    if matrix.shape != (3, 3) or not np.isfinite(matrix).all():
        raise ValueError("invalid lattice")
    volume = abs(np.linalg.det(matrix)) / len(z)
    if not 1 < volume < 300 or np.max(np.linalg.norm(matrix, axis=1)) > 120:
        raise ValueError("implausible volume or length")
    if near(previous.get(reduced(z), []), volume):
        return None
    points = np.asarray(data["cartesian_site_positions"], dtype="<f8")
    if points.shape != (len(z), 3) or not np.isfinite(points).all():
        raise ValueError("invalid sites")
    frac = points @ np.linalg.inv(matrix)
    if not np.allclose(frac @ matrix, points, rtol=1e-8, atol=1e-7):
        raise ValueError("coordinate conversion failed")
    return z, (frac % 1).tobytes(), matrix.tobytes()


def read(file, allowed, previous, stats):
    archive = pq.ParquetFile(file)
    for batch in archive.iter_batches(batch_size=4096, columns=COLUMNS, use_threads=False):
        stats["entries"] += batch.num_rows
        batch = batch.filter(pc.starts_with(batch.column("immutable_id"), "oqmd-"))
        for row in batch.to_pylist():
            key = row["immutable_id"]
            if not re.fullmatch(r"oqmd-[0-9]+", key):
                raise ValueError("unexpected OQMD identifier")
            stats["oqmd"] += 1
            try:
                if not eligible(allowed, row["elements"]):
                    stats["outside"] += 1
                    continue
                z = atoms(row)
                spec = cell(row, z, previous)
            except (ValueError, TypeError, KeyError, np.linalg.LinAlgError):
                stats["invalid"] += 1
                continue
            if spec is None:
                stats["overlap"] += 1
                continue
            stats["eligible"] += 1
            yield key, *spec


def stage(folder, samples, database, first=None):
    out = folder / "lemat_oqmd.db"
    if out.exists() or out.with_suffix(".lines").exists():
        raise FileExistsError(out)
    folder.mkdir(exist_ok=True)
    allowed = masks([r["elements"] for r in json.loads(samples.read_bytes())])
    previous = previously_available(database, "oqmd")
    with TemporaryDirectory(dir=folder) as work:
        tmp = Path(work)
        db = sqlite3.connect(tmp / "staging.db")
        db.execute("create table parts(label text,z blob,frac blob,lat blob)")
        stats = Counter()
        for j, key in enumerate(sorted(CATALOG)):
            if j == 0 and first:
                verify(first, key)
                file = first
            else:
                file = download(tmp, key)
            db.executemany(
                "insert into parts values(?,?,?,?)", read(file, allowed, previous, stats)
            )
            db.commit()
            print(key, dict(stats), flush=True)
        if (
            stats["entries"] != 6_725_590
            or stats["oqmd"] != sum(stats[k] for k in ("outside", "invalid", "overlap", "eligible"))
            or db.execute("select count(*) from parts").fetchone()[0] != stats["eligible"]
            or not stats["eligible"]
        ):
            raise ValueError("inconsistent source totals")
        h = hashlib.sha256()
        for label, z, frac, lat in db.execute("select label,z,frac,lat from parts order by rowid"):
            h.update(label.encode() + z + frac + lat)
        db.close()
        (tmp / "staging.db").replace(out)
    print("coordinate digest", h.hexdigest(), flush=True)
    out.with_suffix(".json").write_text(json.dumps(dict(stats), indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=Path("staging"))
    p.add_argument("--samples", type=Path, default=Path("pxrd-challenge/inputs/samples.json"))
    p.add_argument("--catalog", type=Path, default=Path("ndb/expanded.db"))
    p.add_argument("--first", type=Path, help="optional verified local copy of first parquet")
    a = p.parse_args()
    stage(a.folder, a.samples, a.catalog, a.first)
