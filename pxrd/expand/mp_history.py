"""A dated Materials Project summary, filtered before keeping any structures.

Check each immutable public object and stream a projection of nondeprecated
BY-C structures. Compare the retained cells to the 2026 summary by their
decoration-aware signatures. No challenge metadata enters a request.
"""

import gzip
import hashlib
import io
import json
import re
import time
from collections import Counter
from pathlib import Path

import numpy as np
import orjson
import requests

from pxrd.expand.alternates import summary_signatures
from pxrd.expand.import_db import pymatgen_record
from pxrd.expand.survey import signature
from pxrd.library import SYMBOL, eligible

MANIFEST = Path(__file__).with_suffix(".json")
ROOT = Path("raw/mp25")
HOST = "https://materialsproject-build.s3.amazonaws.com/"
KEY = r"collections/2025-09-25/summary/[a-f0-9-]{36}\.jsonl\.gz"


def layout(entries):
    names = [row["key"] for row in entries]
    if (
        len(entries) != 21
        or sum(row["size"] for row in entries) != 409114391
        or sorted(set(names)) != names
        or not all(re.fullmatch(KEY, name) for name in names)
        or not all(0 < row["size"] < 51_000_000 for row in entries)
    ):
        raise ValueError("expected the complete dated public summary")


def fetch(session, entry):
    tag = '"' + entry["etag"] + '"'
    for attempt in range(4):
        try:
            with session.get(
                HOST + entry["key"], headers={"If-Match": tag}, timeout=(15, 120)
            ) as response:
                response.raise_for_status()
                buf = response.content
                if response.headers.get("ETag") != tag or len(buf) != entry["size"]:
                    raise ValueError("unexpected public file version")
                return buf
        except requests.RequestException:
            if attempt == 3:
                raise
            time.sleep(3 * 2**attempt)


def project(rows, out):
    counts = Counter()
    for line in rows:
        row = orjson.loads(line)
        counts["surveyed"] += 1
        if row["deprecated"] is not False:
            counts["deprecated"] += 1
        elif (row.get("builder_meta") or {}).get("license") != "BY-C":
            counts["other_license"] += 1
        else:
            label = row["material_id"]
            model = row["structure"]
            _, z, x, cell, _ = pymatgen_record(label, model)
            if not z or 0 in z or len(z) > 120 or len(set(z)) > 6:
                counts["unsupported"] += 1
                continue
            out.write(orjson.dumps([label, z, x, cell, model["lattice"]["volume"]]) + b"\n")
            counts["retained"] += 1
    return dict(counts)


def checksum(path):
    with gzip.open(path, "rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def cache(entries):
    layout(entries)
    ROOT.mkdir(parents=True, exist_ok=True)
    with requests.Session() as session:
        for i, row in enumerate(entries):
            path = ROOT / f"{i:02d}.jsonl.gz"
            stamp = path.with_suffix(".json")
            if path.is_file() and stamp.is_file():
                status = json.loads(stamp.read_bytes())
            else:
                data = fetch(session, row)
                sha = hashlib.sha256(data).hexdigest()
                if sha != row.get("sha256", sha):
                    raise ValueError("public summary hash changed")
                tmp = path.with_suffix(".partial")
                with (
                    gzip.GzipFile(fileobj=io.BytesIO(data)) as g,
                    gzip.open(tmp, "wb", compresslevel=1) as out,
                ):
                    counts = project(g, out)
                del data
                status = dict(row, sha256=sha, counts=counts, projected=checksum(tmp))
                stamp.write_text(json.dumps(status))
                tmp.replace(path)
            if any(status[k] != v for k, v in row.items()) or checksum(path) != status["projected"]:
                raise ValueError("projection or registered metadata mismatch")
            print(i, status["counts"], flush=True)
            yield status


def filtered(rows, counts, table, known, added):
    for line in rows:
        key, z, x, lattice, volume = orjson.loads(line)
        if not eligible(table, set(SYMBOL[n] for n in z)):
            counts["ineligible"] += 1
            continue
        cell = np.asarray(lattice, dtype="<f8")
        frac = np.asarray(x, dtype="<f8")
        if (
            cell.shape != (3, 3)
            or frac.shape != (len(z), 3)
            or not np.isfinite(cell).all()
            or not np.isfinite(frac).all()
            or not np.isfinite(volume)
            or volume < 1e-6
            or not np.isclose(abs(np.linalg.det(cell)), volume, rtol=2e-6)
        ):
            raise ValueError("invalid public record")
        h = signature(bytes(z), (frac % 1).tobytes(), cell.tobytes())
        if h in known:
            counts["in_summary"] += 1
        elif h in added:
            counts["repeated"] += 1
        else:
            added.add(h)
            yield key, z, frac, cell, False


def stream(counts, table):
    entries = json.loads(MANIFEST.read_bytes())
    layout(entries)
    public = summary_signatures(Path("staging/mp26c.lines"))
    added = set()
    for i, part in enumerate(entries):
        file = ROOT / f"{i:02d}.jsonl.gz"
        if checksum(file) != part["projected"]:
            raise ValueError("public projection has changed")
        counts.update(part["counts"])
        with gzip.open(file, "rb") as g:
            yield from filtered(g, counts, table, public, added)
    if counts["retained"] != len(added) + sum(
        counts[k] for k in ("repeated", "ineligible", "in_summary")
    ):
        raise ValueError("public release count mismatch")


if __name__ == "__main__":
    registered = json.loads(MANIFEST.read_bytes())
    if list(cache(registered)) != registered:
        raise ValueError("mismatch with the registered release")
