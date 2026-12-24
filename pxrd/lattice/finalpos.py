"""Recover published final cells from AFLOW vasprun files with missing archive fields.

Read only the 151 public records from the precomputed N availability check.
Keep raw XML outside the repository. Require a final structure in the same
cell setting and with the same element counts as the indexed public metadata.
"""

import argparse
import hashlib
import json
import re
import sqlite3
import time
from collections import Counter
from pathlib import Path
from xml.etree import ElementTree

import numpy as np
import requests

from pxrd.expand.nomad import BASE
from pxrd.lattice.public import Z, basis

EXPECTED = "3034baefe33bdd0b0025f8bffce10438c891669505a49bc8eb46e1fabff0b0af"
BASENAME = "vasprun.xml.relax2"
LIMIT = 24 * 1024 * 1024


def selected(cache):
    from pxrd.lattice.acquire import iterate

    rows = list(iterate(cache))
    keys = sorted(row["entry_id"] for row in rows)
    if (
        len(keys) != 151
        or len(set(keys)) != len(keys)
        or not all(re.fullmatch("[a-zA-Z0-9_-]{28}", k) for k in keys)
        or hashlib.sha256("\n".join(keys).encode()).hexdigest() != EXPECTED
    ):
        raise ValueError("wrong public IDs")
    for row in rows:
        archive = row["archive"]
        if archive["metadata"]["mainfile"].split("/")[-1] != BASENAME or "results" in archive:
            raise ValueError("use only archived second relaxations with absent results")
    return keys


def get(client, key):
    if not re.fullmatch("[a-zA-Z0-9_-]{28}", key):
        raise ValueError("expected public entry ID")
    for attempt in range(5):
        try:
            with client.get(BASE + key + "/raw/" + BASENAME, timeout=(15, 60), stream=True) as resp:
                if resp.status_code in (404, 410):
                    return None
                resp.raise_for_status()
                data = bytearray()
                for block in resp.iter_content(65536):
                    data.extend(block)
                    if len(data) > LIMIT:
                        raise ValueError("unexpected raw file size")
                return bytes(data)
        except requests.RequestException as e:
            if attempt == 4:
                raise
            backoff = 3 * 2**attempt
            if e.response is not None:
                if e.response.status_code not in (408, 429, 500, 502, 503, 504):
                    raise
                delay = e.response.headers.get("Retry-After", "")
                if delay.isdigit():
                    backoff = max(backoff, int(delay))
            time.sleep(backoff)


def parse(blob, expected, gram):
    if len(blob) > LIMIT or b"<!DOCTYPE" in blob or b"<!ENTITY" in blob:
        raise ValueError("unexpected XML input")
    root = ElementTree.fromstring(blob)
    final = root.findall("./structure[@name='finalpos']")
    if root.tag != "modeling" or len(final) != 1:
        raise ValueError("missing or ambiguous final cell")
    symbols = root.findall("./atominfo/array[@name='atoms']/set/rc/c[1]")
    z = bytes(Z.get(s.text.strip(), 0) for s in symbols if s.text)
    if not z or 0 in z or sorted(z) != sorted(expected):
        raise ValueError("composition changed")

    def vectors(name, count):
        rows = final[0].findall(name + "/v")
        matrix = np.array([[float(v) for v in row.text.split()] for row in rows], dtype="<f8")
        if matrix.shape != (count, 3) or not np.isfinite(matrix).all():
            raise ValueError("invalid coordinates")
        return matrix

    cell = vectors("./crystal/varray[@name='basis']", 3)
    frac = vectors("./varray[@name='positions']", len(z))
    if abs(np.linalg.det(cell)) < 1.0e-6 or not np.allclose(
        cell @ cell.T, gram, rtol=1e-6, atol=1e-6
    ):
        raise ValueError("cell setting changed")
    return z, (frac % 1.0).tobytes(), cell.tobytes()


def fetch(folder, keys):
    folder.mkdir(parents=True, exist_ok=True)
    started = time.monotonic()
    with requests.Session() as client:
        for j, key in enumerate(keys, 1):
            dest = folder / (key + ".xml")
            if not dest.exists():
                data = get(client, key)
                if data:
                    tmp = dest.with_suffix(".pending")
                    tmp.write_bytes(data)
                    tmp.replace(dest)
                time.sleep(0.5)
            if j in (1, len(keys)) or j % 10 == 0:
                print("examined", j, round(time.monotonic() - started, 1), flush=True)


def stage(folder, metadata, keys, out):
    from pxrd.lattice.surrogate import atoms

    if any(out.with_suffix(ext).exists() for ext in (".db", ".lines", ".json", ".pending")):
        raise FileExistsError(out)
    table = np.load(metadata, mmap_mode="r", allow_pickle=False)
    allowed = {v.encode() for v in keys}
    index = {r.decode(): i for i, r in enumerate(table["id"]) if r in allowed}
    if index.keys() != set(keys):
        raise ValueError("missing public metadata")
    data = []
    stats = Counter(rows=len(keys))
    h = hashlib.sha256()
    files = hashlib.sha256()
    for key in keys:
        raw = folder / (key + ".xml")
        if not raw.exists():
            stats["unavailable"] += 1
            continue
        row = table[index[key]]
        other = basis(row["lengths_angles"][None])[0]
        blob = raw.read_bytes()
        files.update(key.encode() + hashlib.sha256(blob).digest())
        try:
            record = parse(blob, atoms(row), other @ other.T)
        except (ValueError, ElementTree.ParseError) as exc:
            print("ignored public entry", key, str(exc)[:128], flush=True)
            stats["unsupported"] += 1
            continue
        h.update(key.encode() + b"".join(record))
        data.append((key, *record))
        stats["eligible"] += 1
    if not data:
        raise ValueError("no usable public coordinates")
    db = sqlite3.connect(out.with_suffix(".pending"))
    try:
        with db:
            db.execute("create table parts(label text primary key,z blob,frac blob,lat blob)")
            db.executemany("insert into parts values(?,?,?,?)", data)
    finally:
        db.close()
    out.with_suffix(".json").write_text(json.dumps(stats))
    out.with_suffix(".pending").rename(out.with_suffix(".db"))
    print(dict(stats), "source hash", files.hexdigest(), "coordinates", h.hexdigest(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("cache", type=Path)
    p.add_argument("xml", type=Path)
    p.add_argument("metadata", type=Path)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    ids = selected(args.cache)
    if args.fetch:
        fetch(args.xml, ids)
    else:
        stage(args.xml, args.metadata, ids, Path("staging/nomad_xml"))
