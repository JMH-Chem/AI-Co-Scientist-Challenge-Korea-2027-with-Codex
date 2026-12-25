"""Fetch public electronic structure metadata from NOMAD, then selected public structure records.

No observation, validation ID, chemistry, CIF or credentials enter the requests.
Use the public entries API with a single cursor and a restartable on-disk cache.
"""

import argparse
import gzip
import hashlib
import os
import time
from pathlib import Path

import orjson
import requests

BASE = "https://nomad-lab.eu/prod/v1/api/v1/entries/"
META = [
    "entry_id",
    "mainfile",
    "results.material.elements_exclusive",
    "optimade.nsites",
    "results.properties.structures.structure_original.lattice_parameters.*",
    "results.material.symmetry.space_group_number",
    "results.material.chemical_formula_reduced",
]
COORDS = {
    "metadata": {
        "mainfile": "*",
        "optimade": {
            "species_at_sites": "*",
            "lattice_vectors": "*",
            "cartesian_site_positions": "*",
        },
    }
}


def request(client, query, archive=False):
    route = "archive/query" if archive else "query"
    for attempt in range(8):
        delay = min(180, 3 * 2**attempt)
        try:
            r = client.post(BASE + route, json=query, timeout=(20, 150))
            if r.status_code in (408, 429, 500, 502, 503, 504):
                if retry := r.headers.get("Retry-After"):
                    if retry.isdigit():
                        delay = max(delay, int(retry))
                raise RuntimeError(f"status {r.status_code}")
            if r.status_code != 200:
                raise ValueError(f"unexpected response {r.status_code}: {r.text[:250]}")
            return orjson.loads(r.content)
        except (requests.RequestException, RuntimeError, orjson.JSONDecodeError) as exc:
            if attempt == 7:
                raise
            print(f"retry {attempt + 1} in {delay}s: {str(exc)[:150]}", flush=True)
            time.sleep(delay)


def read(path):
    return orjson.loads(gzip.decompress(path.read_bytes()))


def save(path, data):
    blob = orjson.dumps(data, option=orjson.OPT_SORT_KEYS)
    temp = path.with_suffix(".partial")
    temp.write_bytes(gzip.compress(blob, compresslevel=2, mtime=0))
    os.replace(temp, path)
    return hashlib.sha256(blob).hexdigest()


def validate(page, after, expected):
    info, data = page["pagination"], page["data"]
    keys = [row["entry_id"] for row in data]
    if not keys or keys != sorted(set(keys)) or (after is not None and keys[0] <= after):
        raise ValueError("unexpected order or repeated page")
    if expected is not None and expected != info["total"]:
        raise ValueError(f"snapshot changed from {expected} to {info['total']}")
    cursor = info.get("next_page_after_value")
    if cursor and cursor != keys[-1]:
        raise ValueError("invalid page cursor")
    return cursor, info["total"]


EXTERNAL = ("AFLOW", "OQMD", "Materials Project")


def verify_source(page, source):
    if source not in EXTERNAL or any(
        row.get("external_db", "AFLOW") != source for row in page["data"]
    ):
        raise ValueError("different NOMAD provenance in cache or response")


def download(root, size=5000, stop=None, source="AFLOW"):
    if source not in EXTERNAL or not 1 <= size <= 5000:
        raise ValueError("invalid NOMAD source or page size")
    # Preserve the original AFLOW query and the exact bytes of its snapshots.
    fields = META if source == "AFLOW" else [*META, "external_db"]
    root.mkdir(exist_ok=True, parents=True)
    start = time.monotonic()
    after = expected = None
    count = page_no = 0
    with requests.Session() as client:
        while stop is None or page_no < stop:
            path = root / f"meta-{page_no:05}.json.gz"
            if path.exists():
                page = read(path)
                verify_source(page, source)
                after, expected = validate(page, after, expected)
            else:
                query = {
                    "owner": "public",
                    "query": {"external_db": source},
                    "pagination": {"page_size": size, "order_by": "entry_id", "order": "asc"},
                    "required": {"include": fields},
                }
                if after:
                    query["pagination"]["page_after_value"] = after
                page = request(client, query)
                verify_source(page, source)
                after, expected = validate(page, after, expected)
                save(path, page)
                # Throttle even when the server responds from a fast cache.
                time.sleep(0.3)
            count += len(page["data"])
            page_no += 1
            if page_no <= 3 or page_no % 10 == 0 or count >= expected:
                print(page_no, count, "/", expected, round(time.monotonic() - start, 1), flush=True)
            if count == expected:
                return
            if count > expected or not after:
                raise ValueError("truncated or inconsistent metadata")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("--size", type=int, default=5000)
    parser.add_argument("--pages", type=int)
    parser.add_argument("--source", choices=EXTERNAL, default="AFLOW")
    args = parser.parse_args()
    download(args.root, args.size, args.pages, args.source)
