"""Fetch and validate only shortlisted public NOMAD coordinates, with restartable batches."""

import argparse
import hashlib
import json
import re
import sqlite3
import time
from collections import Counter
from pathlib import Path

import numpy as np
import requests

from pxrd.expand.nomad import COORDS, EXTERNAL, read, request, save
from pxrd.lattice.public import Z
from pxrd.lattice.screen import merge
from pxrd.library import eligible, masks


def budget(record, chosen, wide, narrow):
    """Avoid unnecessary public downloads if the existing fit explains the input."""
    if not 0 <= narrow <= wide or not chosen:
        raise ValueError("unexpected retrieval budget")
    item = record["levels"][len(chosen) - 1]
    if chosen != item["rows"]:
        raise ValueError("predictions and profiles do not match")
    if item["dev"] > 8501 * 1.09 or item["positive"] > 8 or item["missing"] > 0:
        return wide
    return narrow


def selected(directories, limit, threshold, combined=False, profiles=None, narrow=10):
    names, ids, scores = merge(directories, limit, combined)
    if profiles:
        from pxrd.refit.select import read as read_fits

        fits, choices = map(read_fits, profiles)
        if set(names) != fits.keys() or fits.keys() != choices.keys():
            raise ValueError("inputs changed across stages")
        counts = [budget(fits[k], choices[k]["mixed"], limit, narrow) for k in names]
        print("wide budget", counts.count(limit), "total", sum(counts), flush=True)
    else:
        counts = [limit] * len(ids)
    result = set()
    for row, values, count in zip(ids, scores, counts):
        for key, score in zip(row[:count], values[:count]):
            if key and score >= threshold:
                key = key.decode("ascii")
                if not re.fullmatch(r"[A-Za-z0-9_-]{20,64}", key):
                    raise ValueError("invalid public record ID")
                result.add(key)
    return sorted(result)


def iterate(root):
    for path in sorted(root.glob("batch-*.json.gz")):
        data = read(path)
        if data["pagination"]["total"] != len(data["data"]):
            raise ValueError(f"incomplete batch {path}")
        yield from data["data"]


# Separate cache for older archive entries lacking an OPTIMADE section.
ORIGINAL = {
    "metadata": {"mainfile": "*"},
    "results": {"properties": {"structures": {"structure_original": "*"}}},
}


def download(root, ids, batch_size=160, pages=None, original=False, source="AFLOW"):
    if source not in EXTERNAL or (original and source != "AFLOW"):
        raise ValueError("unsupported NOMAD archive")
    if not 1 <= batch_size <= 320:
        raise ValueError("use modest archive batches")
    root.mkdir(parents=True, exist_ok=True)
    present = {r["entry_id"] for r in iterate(root)}
    fresh = sorted(set(ids) - present)
    if not all(re.fullmatch(r"[A-Za-z0-9_-]{20,64}", i) for i in fresh):
        raise ValueError("expected public NOMAD IDs")
    print("selected, cached, requested", len(ids), len(ids) - len(fresh), len(fresh), flush=True)
    start = time.monotonic()
    with requests.Session() as client:
        for n, j in enumerate(range(0, len(fresh), batch_size)):
            if pages is not None and n >= pages:
                break
            group = fresh[j : j + batch_size]
            key = hashlib.sha256("\n".join(group).encode()).hexdigest()
            payload = {
                "owner": "public",
                "query": {"external_db": source, "entry_id:any": group},
                "pagination": {"page_size": len(group)},
                "required": ORIGINAL if original else COORDS,
            }
            page = request(client, payload, archive=True)
            if sorted(v["entry_id"] for v in page["data"]) != group:
                raise ValueError("NOMAD archive response did not include every requested entry")
            save(root / f"batch-{key}.json.gz", page)
            if n < 3 or (n + 1) % 10 == 0 or j + batch_size >= len(fresh):
                print(
                    "downloaded",
                    j + len(group),
                    len(fresh),
                    round(time.monotonic() - start, 2),
                    flush=True,
                )
            time.sleep(0.5)


def decode(row, allowed, expected="relax2", original=False):
    meta = row["archive"]["metadata"]
    if expected not in ("relax2", "static", "bands", "relax1"):
        raise ValueError("unregistered calculation stage")
    if meta["mainfile"].split("/")[-1].split(".")[:3] != ["vasprun", "xml", expected]:
        raise ValueError("unexpected calculation stage")
    if original:
        geometry = row["archive"]["results"]["properties"]["structures"]["structure_original"]
    else:
        geometry = meta["optimade"]
    symbols = geometry["species_at_sites"]
    if not symbols or not eligible(allowed, set(symbols)):
        raise ValueError("invalid composition")
    z = bytes(Z[s] for s in symbols)
    cell = np.asarray(geometry["lattice_vectors"], dtype="<f8")
    xyz = np.asarray(geometry["cartesian_site_positions"], dtype="<f8")
    if original:
        # The NOMAD archive expresses Cartesian positions and vectors in SI.
        # Do not infer or rescale anything in the OPTIMADE path used by N.
        cell = cell * 1e10
        xyz = xyz * 1e10
    if (
        0 in z
        or cell.shape != (3, 3)
        or xyz.shape != (len(z), 3)
        or not np.isfinite(cell).all()
        or not np.isfinite(xyz).all()
        or abs(np.linalg.det(cell)) < 1.0e-6
    ):
        raise ValueError("invalid archived structure")
    frac = (xyz @ np.linalg.inv(cell)) % 1.0
    return z, frac.tobytes(), cell.tobytes()


def stage(root, ids, inputs, shard, stages=None, original=False):
    if stages is not None and stages.keys() != set(ids):
        raise ValueError("expected one stage for every shortlisted structure")
    allowed = masks([s["elements"] for s in json.loads((inputs / "samples.json").read_text())])
    directory = Path("staging")
    directory.mkdir(exist_ok=True)
    out = directory / (shard + ".db")
    if any(out.with_suffix(s).exists() for s in [".db", ".part", ".lines"]):
        raise FileExistsError(shard)
    db = sqlite3.connect(out.with_suffix(".part"))
    db.execute("create table incoming(label text primary key,z blob,frac blob,lat blob)")
    wanted = set(ids)
    stats = Counter()
    for record in iterate(root):
        label = record["entry_id"]
        if label not in wanted:
            continue
        wanted.remove(label)
        stats["rows"] += 1
        try:
            z, f, c = decode(
                record, allowed, stages[label] if stages is not None else "relax2", original
            )
        except (KeyError, ValueError, TypeError, np.linalg.LinAlgError):
            stats["unsupported"] += 1
            continue
        db.execute("insert into incoming values(?,?,?,?)", (label, z, f, c))
        stats["eligible"] += 1
    if wanted or not stats["eligible"]:
        raise RuntimeError(f"archive missing {len(wanted)} records or no valid structures")
    db.execute("create table parts as select * from incoming order by label")
    db.execute("drop table incoming")
    db.commit()
    h = hashlib.sha256()
    for row in db.execute("select label,z,frac,lat from parts order by rowid"):
        h.update(row[0].encode())
        for item in row[1:]:
            h.update(item)
    db.close()
    out.with_suffix(".json").write_text(json.dumps(stats))
    out.with_suffix(".part").rename(out)
    print(shard, dict(stats), "coordinate SHA256", h.hexdigest(), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("cache", type=Path)
    parser.add_argument("folders", type=Path, nargs="+")
    parser.add_argument("--limit", type=int, required=True)
    parser.add_argument("--combined", action="store_true")
    parser.add_argument("--profiles", nargs=2, type=Path, metavar=("FITS", "PREDICTIONS"))
    parser.add_argument("--narrow", type=int, default=10)
    parser.add_argument("--threshold", type=float, default=-np.inf)
    parser.add_argument("--pages", type=int)
    parser.add_argument("--stage")
    parser.add_argument("--batch", type=int, default=160)
    parser.add_argument("--inputs", type=Path, default=Path("pxrd-challenge/inputs"))
    args = parser.parse_args()
    ids = selected(
        args.folders, args.limit, args.threshold, args.combined, args.profiles, args.narrow
    )
    print("public IDs", len(ids), hashlib.sha256("\n".join(ids).encode()).hexdigest(), flush=True)
    if args.stage:
        stage(args.cache, ids, args.inputs, args.stage)
    else:
        download(args.cache, ids, args.batch, args.pages)
