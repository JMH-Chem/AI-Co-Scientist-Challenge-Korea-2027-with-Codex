"""Download complete public MC3D subsets, ordered by public OPTIMADE ID.

No user inputs or query-specific element filters leave the machine. Keep
source coordinates in a stand-alone local cache. Store only release hashes
and aggregate diagnostics in the repository.
"""

import argparse
import hashlib
import json
import subprocess
from pathlib import Path

import numpy as np

from pxrd.library import SYMBOL

SOURCES = {"mc3d-pbe-v1": 34970, "mc3d-pbesol-v1": 34111, "mc3d-pbesol-v2": 33142}
FIELDS = (
    "elements,nsites,species_at_sites,lattice_vectors,cartesian_site_positions,"
    "structure_features,dimension_types,_mcloud_cell_volume"
)
LIMIT = 500
NUMBERS = {s: i for i, s in enumerate(SYMBOL) if i}


def url(name, offset):
    if name not in SOURCES or offset not in range(0, SOURCES[name], LIMIT):
        raise ValueError("unknown MC3D page")
    return (
        f"https://optimade.materialscloud.org/main/{name}/v1/structures?"
        f"page_limit={LIMIT}&page_offset={offset}&sort=id&response_fields={FIELDS}"
    )


def records(name, page, offset, start):
    if page["meta"]["data_available"] != SOURCES[name]:
        raise ValueError("MC3D release has changed")
    data = page["data"]
    if len(data) != min(SOURCES[name] - offset, LIMIT):
        raise ValueError("incomplete MC3D page")
    for row in data:
        if row["type"] != "structures" or not isinstance(row["id"], str) or row["id"] <= start:
            raise ValueError("unordered or duplicate records")
        start = row["id"]
    return data


def stream(name, folder, fetch=False):
    root = folder / name
    if fetch:
        root.mkdir(parents=True, exist_ok=True)
    last = ""
    for offset in range(0, SOURCES[name], LIMIT):
        path = root / f"{offset}.json"
        if not path.is_file() and fetch:
            temp = path.with_suffix(".part")
            subprocess.run(
                [
                    "curl",
                    "-fsS",
                    "--max-time",
                    "120",
                    "--retry",
                    "4",
                    "-o",
                    str(temp),
                    url(name, offset),
                ],
                check=True,
            )
            data = records(name, json.loads(temp.read_bytes()), offset, last)
            temp.replace(path)
        else:
            data = records(name, json.loads(path.read_bytes()), offset, last)
        last = data[-1]["id"]
        if fetch and offset % 5000 == 0:
            print(name, offset, flush=True)
        yield from data


def convert(row):
    a = row["attributes"]
    if a["structure_features"] or a["dimension_types"] != [1, 1, 1]:
        return None
    symbols = a["species_at_sites"]
    if set(symbols) != set(a["elements"]) or not set(symbols) <= NUMBERS.keys():
        raise ValueError("inconsistent or disordered MC3D species")
    x = np.asarray(a["cartesian_site_positions"], dtype=float)
    lat = np.asarray(a["lattice_vectors"], dtype=float)
    reported = a["_mcloud_cell_volume"]
    if (
        not symbols
        or len(symbols) != a["nsites"]
        or x.shape != (len(symbols), 3)
        or lat.shape != (3, 3)
        or not np.isfinite(x).all()
        or not np.isfinite(lat).all()
        or abs(np.linalg.det(lat)) < 1e-6
        or (
            reported is not None
            and (reported <= 0 or not np.isclose(abs(np.linalg.det(lat)), reported, rtol=2e-6))
        )
    ):
        raise ValueError("inconsistent MC3D geometry")
    return row["id"], [NUMBERS[s] for s in symbols], x, lat, True


def digest(name, folder, fetch=False):
    checksum = hashlib.sha256()
    count = missing = 0
    for row in stream(name, folder, fetch):
        blob = json.dumps(row, sort_keys=True, separators=(",", ":"), allow_nan=False).encode()
        checksum.update(blob + b"\n")
        count += convert(row) is not None
        missing += row["attributes"]["_mcloud_cell_volume"] is None
    return dict(
        total=SOURCES[name], ordered=count, missing_volume=missing, sha256=checksum.hexdigest()
    )


def rows(name, counts, folder=Path("surveys")):
    key = name.replace("_", "-")
    manifest = json.loads(Path(__file__).with_suffix(".json").read_text())
    if digest(key, folder) != manifest[key]:
        raise ValueError("MC3D data changed")
    for row in stream(key, folder):
        counts["surveyed"] += 1
        if (data := convert(row)) is not None:
            yield data
        else:
            counts["skipped"] += 1


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("names", nargs="+", choices=list(SOURCES))
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    for name in args.names:
        print(name, json.dumps(digest(name, args.folder, args.fetch)), flush=True)
