"""Import the additional PBE 3D IDs present only in the official Alexandria release."""

import bz2
import hashlib
import json
import time
from concurrent.futures import ProcessPoolExecutor
from functools import lru_cache
from pathlib import Path

import numpy as np
import orjson
import pyarrow.parquet as pq
import requests

from pxrd.expand import SHARDS
from pxrd.expand.import_db import RAW, collect, pymatgen_record

URL = "https://alexandria.icams.rub.de/data/pbe/2025.07.02/"
EXPECTED = {
    filename: digest
    for digest, filename in (
        line.split()
        for line in Path(__file__).with_name("alexandria.sha256").read_text().splitlines()
    )
}


def inventory():
    records = np.zeros(150000000, dtype=bool)
    for path in sorted(RAW.glob("train-*-of-00030.parquet")):
        ids = pq.read_table(path, columns=["material_id"])["material_id"].to_pylist()
        records[[int(s[3:]) for s in ids]] = True
    assert int(records.sum()) == 5068744
    np.save("alexids.npy", np.packbits(records))


@lru_cache(maxsize=1)
def membership():
    return np.load("alexids.npy", mmap_mode="r")


def download(name):
    if (RAW / name).is_file():
        return (RAW / name).read_bytes()
    for attempt in range(4):
        try:
            result = requests.get(URL + name, timeout=100)
            result.raise_for_status()
            return result.content
        except requests.RequestException:
            if attempt == 3:
                raise
            time.sleep(3)


def official(i, counts):
    bits = membership()
    name = f"alexandria_{i:05d}.json.bz2"
    data = download(name)
    digest = hashlib.sha256(data).hexdigest()
    if digest != EXPECTED[name]:
        raise ValueError(f"Checksum mismatch for {name}")
    Path(f"staging/pbe{i:02d}.sha256").write_text(digest + "  " + name + "\n")
    header = b'{"@module": "pymatgen.entries.computed_entries", "@class": "ComputedStructureEntry"'
    start = b'{"entries": [' + header
    sep = b", " + header
    dec = bz2.BZ2Decompressor()
    carry = b""
    for b in range(0, len(data), 1024 * 1024):
        block = carry + dec.decompress(data[b : b + 1024 * 1024])
        if b == 0:
            assert block.startswith(start)
            block = block[len(start) :]
        entries = block.split(sep)
        carry = entries.pop()
        if dec.eof:
            entries.append(carry)
        for part in entries:
            tag = b'"mat_id": "agm'
            k = part.index(tag) + len(tag)
            key = int(part[k : part.index(b'"', k)])
            if key // 8 < len(bits) and int(bits[key // 8]) & (128 >> (key % 8)):
                counts["hf_same_id"] += 1
                continue
            try:
                row = orjson.loads(header + part)
            except ValueError:
                row, _ = json.JSONDecoder().raw_decode((header + part).decode())
            yield pymatgen_record(row["data"]["mat_id"], row["structure"])
    assert dec.eof
    assert counts["rows"] + counts["hf_same_id"] == 100000 or i == 57


def task(name):
    from pxrd.expand.precompute import init, prepare

    collect(name)
    init()
    prepare(name)


if __name__ == "__main__":
    import sys

    if not Path("alexids.npy").exists():
        inventory()
    with ProcessPoolExecutor(int(sys.argv[1]) if len(sys.argv) > 1 else 3) as pool:
        list(pool.map(task, SHARDS))
