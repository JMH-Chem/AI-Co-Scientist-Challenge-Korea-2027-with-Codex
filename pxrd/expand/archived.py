"""Independent OQMD and Materials Project calculations preserved in NOMAD.

Select public records locally from chemistry and source metadata. Exclude
near-duplicate formula/volume pairs before download when that field exists.
Check coordinates independently before writing a separate, ordered shard.
"""

import argparse
import hashlib
import json
import re
import sqlite3
from bisect import bisect_left
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import orjson

from pxrd.expand import nomad
from pxrd.expand.merge import reduced
from pxrd.lattice import acquire
from pxrd.lattice.public import Z
from pxrd.lattice.transfer import composition
from pxrd.library import eligible, masks

SOURCES = {"oqmd": ("OQMD", 623129), "mp": ("Materials Project", 282648)}
TOLERANCE = 1e-5
N_ROWS = 4597832


def previously_available(database, name):
    """Use only rows from the corresponding public source in N."""
    files = ("oqmd",) if name == "oqmd" else ("mp500", "mp", "mp23", "mp26c")
    result = defaultdict(list)
    db = sqlite3.connect(database.resolve().as_uri() + "?mode=ro&immutable=1", uri=True)
    try:
        if db.execute("select count(*) from systems").fetchone()[0] != N_ROWS:
            raise ValueError("expected the N public database")
        choices = ",".join("?" * len(files))
        records = db.execute(
            f"select formula,length(numbers),cell from systems where source in ({choices})", files
        )
        while batch := records.fetchmany(8192):
            codes, sizes, lattices = zip(*batch)
            cells = np.frombuffer(b"".join(lattices), "<f8").reshape(-1, 3, 3)
            values = np.abs(np.linalg.det(cells)) / (np.array(sizes) // 4)
            if not np.isfinite(values).all() or min(values) <= 0:
                raise ValueError("invalid public unit cells")
            for code, v in zip(codes, np.log(values).tolist()):
                result[code].append(v)
    finally:
        db.close()
    if sum(map(len, result.values())) != (627204 if name == "oqmd" else 249196):
        raise ValueError("source catalogue size mismatch")
    for values in result.values():
        values.sort()
    return result


def near(values, volume):
    if not np.isfinite(volume) or volume <= 0:
        raise ValueError("invalid volume")
    val = np.log(volume)
    pos = bisect_left(values, val - TOLERANCE)
    return pos < len(values) and values[pos] <= val + TOLERANCE


def geometry(row, n):
    cell = (
        row.get("results", {})
        .get("properties", {})
        .get("structures", {})
        .get("structure_original", {})
        .get("lattice_parameters")
    )
    if not cell or not all(k in cell for k in ("a", "b", "c", "alpha", "beta", "gamma")):
        return None
    sides = np.array([cell[k] * 1e10 for k in ("a", "b", "c")])
    cos = np.cos([cell[k] for k in ("alpha", "beta", "gamma")])
    gram = 1 + 2 * cos.prod() - cos @ cos
    if not gram > 0 or not np.all(sides > 0):
        return None
    return float(sides.prod() * np.sqrt(gram) / n)


def selection(row, allowed, volumes):
    material = row.get("results", {}).get("material", {})
    n = row.get("optimade", {}).get("nsites", 0)
    if not isinstance(n, int) or not 1 <= n <= 120:
        return "size"
    try:
        elements, counts = composition(material, n)
        names = material["elements_exclusive"].split()
        if len(names) > 6 or not eligible(allowed, names):
            return "chemistry"
    except (ValueError, KeyError, TypeError, AttributeError):
        return "formula"
    formula = reduced(bytes(z for z, count in zip(elements, counts) for _ in range(count)))
    v = geometry(row, n)
    if v is not None and near(volumes.get(formula, []), v):
        return "overlap"
    return dict(file=row["mainfile"], formula=formula.hex(), n=n, v=v)


def collect(root, name, allowed, volumes):
    source, total = SOURCES[name]
    after = None
    stats = Counter()
    picks = {}
    h = hashlib.sha256()
    paths = sorted((root / name).glob("meta-*.json.gz"))
    for j, path in enumerate(paths):
        if path.name != f"meta-{j:05}.json.gz":
            raise ValueError("gap in NOMAD pages")
        page = nomad.read(path)
        nomad.verify_source(page, source)
        after, _ = nomad.validate(page, after, total)
        if not after and j + 1 != len(paths):
            raise ValueError("unexpected pages after last cursor")
        h.update(orjson.dumps(page, option=orjson.OPT_SORT_KEYS))
        for item in page["data"]:
            result = selection(item, allowed, volumes)
            if isinstance(result, str):
                stats[result] += 1
                continue
            picks[item["entry_id"]] = result
            stats["volume" if result["v"] is not None else "no_volume"] += 1
    if sum(stats.values()) != total or len(picks) != stats["volume"] + stats["no_volume"]:
        raise ValueError("incomplete NOMAD release")
    data = orjson.dumps(picks, option=orjson.OPT_SORT_KEYS)
    print(
        source,
        "catalogue",
        h.hexdigest(),
        dict(stats),
        len(picks),
        "list",
        hashlib.sha256(data).hexdigest(),
        flush=True,
    )
    return data


def prepare(root, name, source_db, samples):
    fields = json.loads(samples.read_bytes())
    allowed = masks([v["elements"] for v in fields])
    data = collect(root, name, allowed, previously_available(source_db, name))
    with (root / (name + "-wanted.json")).open("xb") as out:
        out.write(data)


def number(label):
    # OQMD often preserves VASP potential names rather than bare elements.
    # Restrict suffixes to known variants, and check the independent reported
    # chemical formula and count before accepting the resulting assignment.
    match = re.fullmatch(r"([A-Z][a-z]?)(?:_(?:sv|pv|d|h|s|2|3|GW|sv_GW))?", label)
    if not match or match[1] not in Z:
        raise ValueError("unsupported potential symbol")
    return Z[match[1]]


def decode(row, expected):
    meta = row["archive"]["metadata"]
    if meta["mainfile"] != expected["file"]:
        raise ValueError("NOMAD record changed")
    atoms = meta["optimade"]
    z = bytes(number(s) for s in atoms["species_at_sites"])
    if len(z) != expected["n"] or not z or 0 in z or reduced(z).hex() != expected["formula"]:
        raise ValueError("archive composition changed")
    xyz = np.asarray(atoms["cartesian_site_positions"], dtype="<f8")
    cell = np.asarray(atoms["lattice_vectors"], dtype="<f8")
    if (
        xyz.shape != (len(z), 3)
        or cell.shape != (3, 3)
        or not np.isfinite(xyz).all()
        or not np.isfinite(cell).all()
    ):
        raise ValueError("invalid coordinates")
    v = abs(np.linalg.det(cell)) / len(z)
    if not 1.0 < v < 300 or np.max(np.linalg.norm(cell, axis=1)) > 120:
        raise ValueError("implausible volume or edge")
    if expected["v"] is not None and abs(np.log(v / expected["v"])) > 1e-4:
        raise ValueError("archive volume changed")
    frac = (xyz @ np.linalg.inv(cell)) % 1
    return z, frac.tobytes(), cell.tobytes(), float(v)


def stage(root, name, catalog, folder):
    import pxrd_cpu

    picks = orjson.loads((root / (name + "-wanted.json")).read_bytes())
    out = folder / ("nomad_" + name + ".db")
    folder.mkdir(exist_ok=True)
    if any(out.with_suffix(s).exists() for s in (".db", ".part", ".lines")):
        raise FileExistsError(out)
    db = sqlite3.connect(out.with_suffix(".part"))
    db.execute(
        "create table incoming(label text primary key,z blob,frac blob,lat blob,signature blob)"
    )
    stats = Counter()
    already = previously_available(catalog, name)
    for row in acquire.iterate(root / (name + "-coords")):
        key = row["entry_id"]
        expected = picks.pop(key)
        try:
            z, frac, cell, v = decode(row, expected)
        except (KeyError, TypeError, ValueError, np.linalg.LinAlgError):
            stats["invalid"] += 1
            continue
        if near(already.get(reduced(z), []), v):
            stats["overlap"] += 1
            continue
        sig = hashlib.blake2b(pxrd_cpu.canonical(z, frac, cell), digest_size=16).digest()
        db.execute("insert into incoming values(?,?,?,?,?)", (key, z, frac, cell, sig))
    if picks:
        raise ValueError("incomplete archive selection")
    db.execute(
        "create table parts as select label,z,frac,lat from incoming where label in (select min(label) from incoming group by signature) order by label"
    )
    stats["eligible"] = db.execute("select count(*) from parts").fetchone()[0]
    stats["duplicates"] = (
        db.execute("select count(*) from incoming").fetchone()[0] - stats["eligible"]
    )
    db.execute("drop table incoming")
    db.commit()
    db.execute("vacuum")
    h = hashlib.sha256()
    for key, z, frac, cell in db.execute("select label,z,frac,lat from parts order by rowid"):
        h.update(key.encode() + z + frac + cell)
    db.close()
    if not stats["eligible"]:
        raise ValueError("no eligible materials")
    stats["rows"] = sum(stats.values())
    out.with_suffix(".part").replace(out)
    out.with_suffix(".json").write_text(json.dumps(dict(stats), indent=2))
    print(name, dict(stats), h.hexdigest(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("name", choices=SOURCES)
    p.add_argument("action", choices=("prepare", "download", "stage"))
    p.add_argument("--root", type=Path, default=Path("nomad"))
    p.add_argument("--catalog", type=Path, default=Path("ndb/expanded.db"))
    p.add_argument("--samples", type=Path, default=Path("pxrd-challenge/inputs/samples.json"))
    p.add_argument("--folder", type=Path, default=Path("staging"))
    p.add_argument("--batch", type=int, default=200)
    p.add_argument("--pages", type=int)
    a = p.parse_args()
    if a.action == "prepare":
        prepare(a.root, a.name, a.catalog, a.samples)
    elif a.action == "download":
        target = orjson.loads((a.root / (a.name + "-wanted.json")).read_bytes())
        acquire.download(
            a.root / (a.name + "-coords"),
            list(target),
            batch_size=a.batch,
            pages=a.pages,
            source=SOURCES[a.name][0],
        )
    else:
        stage(a.root, a.name, a.catalog, a.folder)
