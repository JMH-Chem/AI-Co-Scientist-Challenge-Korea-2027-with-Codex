"""Study explicitly attributed AFLOW P1 cells in the MateriaViva Open release.

Read only the public crystal columns. Avoid property predictions, identifiers
of the aggregate collection, legacy-local coordinates and any split fields.
Retain the licence provider and its accession numbers with each local row.
"""

import argparse
import hashlib
import json
import math
import re
import sqlite3
import time
from collections import Counter
from pathlib import Path
from tempfile import TemporaryDirectory

import numpy as np
import pyarrow.parquet as pq
import requests
from pymatgen.core import Lattice, Structure

from pxrd.lattice.public import Z
from pxrd.library import eligible, masks

REVISION = "1193a3f1db5bbe18065df51906de05448c39a912"
ROOT = "https://huggingface.co/datasets/AI4QC/MateriaViva-Open/resolve/" + REVISION + "/"
SOURCES = json.loads(Path(__file__).with_suffix(".json").read_text())
ALLOWED = {
    "nomad",
    "alexandria",
    "oqmd",
    "materials-project",
    "lemat-bulk",
    "cod",
    "mc3d",
    "jarvis-qetb",
    "phonondb",
    "carolina",
}
COLUMNS = [
    "origin_source",
    "licence",
    "licence_from",
    "open_source_ids",
    "elements",
    "n_sites",
    "cif",
    "volume",
]
CELL_KEYS = ["length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"]
SITE_KEYS = [
    "type_symbol",
    "label",
    "symmetry_multiplicity",
    "fract_x",
    "fract_y",
    "fract_z",
    "occupancy",
]


def download(name, folder, sources=SOURCES):
    for attempt in range(4):
        try:
            return fetch(name, folder / str(attempt), sources)
        except (requests.RequestException, ValueError):
            if attempt == 3:
                raise
            time.sleep(3 * 2**attempt)


def fetch(name, folder, sources=SOURCES):
    folder.mkdir()
    spec = sources[name]
    target = folder / Path(name).name
    digest = hashlib.sha256()
    with requests.get(ROOT + name, stream=True, timeout=(25, 150)) as r:
        r.raise_for_status()
        with target.open("xb") as out:
            for block in r.iter_content(1 << 20):
                digest.update(block)
                out.write(block)
    if target.stat().st_size != spec["size"] or digest.hexdigest() != spec["sha256"]:
        raise ValueError("unexpected public parquet checksum")
    return target


def attribution(row):
    provider = row["licence_from"]
    if (
        row["origin_source"] != "aflow"
        or row["licence"] not in ("CC-BY-4.0", "CC0-1.0")
        or provider not in ALLOWED
    ):
        return None
    keys = sorted(
        {
            v
            for v in row["open_source_ids"] or []
            if v.startswith(provider + ":") and v.split(":", 1)[1]
        }
    )
    return keys or None


def parse(cif, expected, volume, elements, *, direct_nomad=False):
    """Allow the compact P1 variant only for directly credited NOMAD cells."""
    prefix, body = cif.split(" _atom_site_type_symbol", 1)
    if not re.search(r"(?m)^_symmetry_Int_Tables_number\s+1\s*$", prefix):
        raise ValueError("only explicit P1 cells are supported")
    if prefix.count("data_") != 1 or prefix.count("loop_") != 2 or "x, y, z" not in prefix:
        raise ValueError("unexpected symmetry records")
    records = [s.split() for s in body.splitlines() if s.strip()]
    fields = [["_atom_site_" + part] for part in SITE_KEYS[1:]]
    if direct_nomad:
        # In P1 a single identity operation maps each site to exactly itself.
        ops = prefix.split("loop_")[1].splitlines()
        if [line.strip() for line in ops if line.strip()] != [
            "_symmetry_equiv_pos_as_xyz",
            "'x, y, z'",
        ]:
            raise ValueError("expected only the identity operation")
        if records[:5] == fields[:1] + fields[2:]:
            records = fields + [v[:2] + ["1"] + v[2:] for v in records[5:]]
    if records[:6] != fields:
        raise ValueError("unknown site columns")
    atoms = records[6:]
    if not 1 <= len(atoms) == expected <= 120 or any(
        len(v) != 7 or v[2] != "1" or float(v[6]) != 1 for v in atoms
    ):
        raise ValueError("unsupported site count or occupancy")
    if set(x[0] for x in atoms) != set(elements):
        raise ValueError("element mismatch")
    values = {
        k: float(v)
        for k, v in re.findall(
            r"(?m)^_cell_(length_[abc]|angle_alpha|angle_beta|angle_gamma)\s+(\S+)", prefix
        )
    }
    lattice = Lattice.from_parameters(*(values[k] for k in CELL_KEYS))
    z = bytes(Z[v[0]] for v in atoms)
    frac = np.asarray([v[3:6] for v in atoms], dtype="<f8")
    if (
        not np.isfinite(frac).all()
        or 0 in z
        or not 1 < lattice.volume / len(z) < 300
        or max(lattice.abc) > 120
    ):
        raise ValueError("unphysical or missing unit cell")
    if direct_nomad and volume is None:
        # This export omits the volume field. Check the metric determinant
        # against a direct calculation from the same six lattice parameters.
        a, b, c, alpha, beta, gamma = (values[k] for k in CELL_KEYS)
        if min(a, b, c) <= 0 or not all(0 < x < 180 for x in (alpha, beta, gamma)):
            raise ValueError("invalid cell parameters")
        x, y, zc = (math.cos(math.radians(t)) for t in (alpha, beta, gamma))
        volume = a * b * c * math.sqrt(1 + 2 * x * y * zc - x * x - y * y - zc * zc)
    if volume is None or not np.isclose(lattice.volume, volume, rtol=1e-5, atol=1e-4):
        raise ValueError("inconsistent volume")
    return z, (frac % 1).tobytes(), np.asarray(lattice.matrix, dtype="<f8").tobytes()


def crosscheck(cif, z, frac, lat):
    """Check the fast path against pymatgen on a deterministic subset."""
    s = Structure.from_str(cif, fmt="cif", primitive=False)
    if not s.is_ordered or not np.allclose(
        s.lattice.matrix, np.frombuffer(lat, "<f8").reshape(3, 3), atol=1e-6
    ):
        raise ValueError("different CIF lattice")
    numbers = np.array(s.atomic_numbers)
    if sorted(numbers) != sorted(z):
        raise ValueError("different elements or counts")
    coords = np.frombuffer(frac, "<f8").reshape(-1, 3)
    available = np.ones(len(z), bool)
    for symbol, x in zip(z, coords):
        d = s.frac_coords - x
        hit = available & (numbers == symbol) & (np.max(abs(d - np.rint(d)), axis=1) < 1.1e-4)
        if not hit.any():
            raise ValueError("CIF site positions disagree")
        available[np.argmax(hit)] = False


def stage(folder, samples, scratch=None):
    allowed = masks([r["elements"] for r in json.loads(samples.read_text())])
    counts = Counter()
    licences = Counter()
    folder.mkdir(exist_ok=True)
    scratch = (scratch or folder) / "viva_aflow.part"
    if scratch.exists() or any((folder / ("viva_aflow" + s)).exists() for s in (".db", ".lines")):
        raise FileExistsError(scratch)
    db = sqlite3.connect(scratch)
    db.execute("create table parts(label text,z blob,frac blob,lat blob)")
    db.execute("create table attribution(licence text,provider text,accessions text)")
    h = hashlib.sha256()
    for name in SOURCES:
        with TemporaryDirectory(dir=folder) as tmp:
            f = download(name, Path(tmp))
            rows = pq.ParquetFile(f)
            local = 0
            for batch in rows.iter_batches(batch_size=2048, columns=COLUMNS, use_threads=False):
                for row in batch.to_pylist():
                    if row["origin_source"] != "aflow":
                        continue
                    counts["rows"] += 1
                    keys = attribution(row)
                    if not keys:
                        counts["no_attribution"] += 1
                        continue
                    elements = row["elements"] or []
                    if (
                        not 1 <= len(elements) <= 6
                        or not all(s in Z for s in elements)
                        or not eligible(allowed, elements)
                    ):
                        counts["outside"] += 1
                        continue
                    try:
                        z, frac, lat = parse(row["cif"], row["n_sites"], row["volume"], elements)
                    except (KeyError, ValueError, TypeError, ArithmeticError):
                        counts["unsupported"] += 1
                        continue
                    if local < 5 or local % 10000 == 0:
                        crosscheck(row["cif"], z, frac, lat)
                        counts["compared"] += 1
                    label = hashlib.sha256(row["cif"].encode()).hexdigest()
                    source = (
                        row["licence"],
                        row["licence_from"],
                        json.dumps(keys, separators=(",", ":")),
                    )
                    licences[source[1]] += 1
                    h.update(label.encode() + z + frac + lat + json.dumps(source).encode())
                    db.execute("insert into parts values(?,?,?,?)", (label, z, frac, lat))
                    db.execute("insert into attribution values(?,?,?)", source)
                    counts["eligible"] += 1
                    local += 1
            rows.close()
            db.commit()
            print(name, dict(counts), dict(licences), flush=True)
    db.close()
    if counts["rows"] != 1146355 or not counts["eligible"]:
        raise ValueError("incomplete AFLOW metadata")
    scratch.replace(folder / "viva_aflow.db")
    (folder / "viva_aflow.json").write_text(json.dumps(dict(counts, credits=licences), indent=2))
    print("coordinates and credits", h.hexdigest(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--folder", type=Path, default=Path("staging"))
    p.add_argument("--samples", type=Path, default=Path("pxrd-challenge/inputs/samples.json"))
    a = p.parse_args()
    a.folder.mkdir(exist_ok=True)
    with TemporaryDirectory(dir=a.folder) as tmp:
        stage(a.folder, a.samples, Path(tmp))
