"""Alternate DFT relaxations in the public Materials Project materials export.

The summary table stores one representative. Read only completed structures
in the calculation entries, never the unrelaxed inputs. No challenge material
or query is sent to the remote server. The requested ranges depend solely on
the public Parquet column layout. A projected file is not a general Parquet
archive and cannot be used with other columns.
"""

import argparse
import hashlib
import json
import time
from pathlib import Path

import pyarrow.parquet as pq
import requests

ROOT = Path("raw")
BASE = "https://materialsproject-build.s3.amazonaws.com/collections/materials/version=2026-09-28/"
LAYOUT = [
    (
        1_068_053_572,
        263_951,
        "992c04726b28affd8acebd778646d1b7-204",
        573_672,
        "eeaaf5e50af0627776539305b4e25f19797db0686b24e5290dc0491ba9035a4d",
    ),
    (
        85_541_109,
        16_208,
        "a9f744f854eadaf952c145277643eba4-17",
        149_944,
        "df3433169bec60a7d3cdc51f474cef31dc49c26ce7e6015fc80148508584c3bf",
    ),
]
KINDS = ("GGA", "GGA_U", "PBESol", "SCAN", "R2SCAN", "HSE")
FIELDS = (
    "lattice.matrix",
    "lattice.volume",
    "sites.list.element.species.list.element.element",
    "sites.list.element.species.list.element.occu",
    "sites.list.element.abc",
)
COLUMNS = ("material_id", "deprecated", "builder_meta.license") + tuple(
    f"entries.{kind}.structure.{part}" for kind in KINDS for part in FIELDS
)
HASHES = Path(__file__).with_suffix(".json")


def merge_ranges(values, gap=524288):
    merged = []
    for start, end in sorted(values):
        if start < 4 or end <= start or (merged and start < merged[-1][1]):
            raise ValueError("overlapping or malformed column chunks")
        if merged and start - merged[-1][1] <= gap:
            merged[-1] = merged[-1][0], end
        else:
            merged.append((start, end))
    return merged


def ranges(file, number):
    size, rows, _, length, expected = LAYOUT[number]
    if file.stat().st_size != size:
        raise ValueError("invalid projected file size")
    with file.open("rb") as f:
        f.seek(size - length)
        if hashlib.sha256(f.read()).hexdigest() != expected:
            raise ValueError("unexpected footer")
    archive = pq.ParquetFile(file)
    if archive.metadata.num_rows != rows:
        raise ValueError("changed row count")
    spans = []
    for i in range(archive.metadata.num_row_groups):
        group = archive.metadata.row_group(i)
        hits = set()
        for j in range(group.num_columns):
            col = group.column(j)
            name = col.path_in_schema
            for prefix in COLUMNS:
                if name == prefix or name.startswith(prefix + "."):
                    start = col.dictionary_page_offset or col.data_page_offset
                    spans.append((start, start + col.total_compressed_size))
                    if prefix in hits:
                        raise ValueError("ambiguous Parquet location")
                    hits.add(prefix)
        if hits != set(COLUMNS):
            raise ValueError("missing Parquet column")
    merged = merge_ranges(spans)
    if not merged or merged[-1][1] > size - length:
        raise ValueError("invalid range in footer")
    return [(size - length, size), *merged]


def digest(file, number):
    checksum = hashlib.sha256()
    total = 0
    parts = ranges(file, number)
    with file.open("rb") as f:
        for a, b in parts:
            f.seek(a)
            data = f.read(b - a)
            if len(data) != b - a:
                raise ValueError("incomplete data")
            checksum.update(data)
            total += b - a
    return dict(parts=len(parts), bytes=total, sha256=checksum.hexdigest())


def block(client, number, start, stop):
    name = f"part-{number:05d}-e9d9bf96-5e0f-4018-aaf9-5f3b4c0e7897-c000.zstd.parquet"
    size, _, etag, _, _ = LAYOUT[number]
    headers = {"Range": f"bytes={start}-{stop - 1}", "If-Match": f'"{etag}"'}
    for attempt in range(4):
        try:
            with client.get(BASE + name, headers=headers, timeout=(15, 80), stream=True) as r:
                r.raise_for_status()
                if (
                    r.status_code != 206
                    or r.headers.get("Content-Range") != f"bytes {start}-{stop - 1}/{size}"
                    or r.headers.get("ETag") != f'"{etag}"'
                ):
                    raise ValueError("wrong archive or range")
                data = r.content
                if len(data) != stop - start:
                    raise ValueError("truncated Parquet column")
                return data
        except requests.RequestException as exc:
            if attempt == 3 or (
                exc.response is not None
                and exc.response.status_code not in (408, 429, 500, 502, 503, 504)
            ):
                raise
            time.sleep(3 * 2**attempt)


def path(number):
    return ROOT / f"mp-relax-{number}.projection"


def fetch(number):
    file = path(number)
    if file.is_file():
        return digest(file, number)
    size, _, _, length, _ = LAYOUT[number]
    file.parent.mkdir(exist_ok=True)
    tmp = file.with_suffix(".pending")
    with requests.Session() as client:
        with tmp.open("wb") as f:
            f.seek(size - length)
            f.write(block(client, number, size - length, size))
        parts = ranges(tmp, number)[1:]
        with tmp.open("r+b") as f:
            for i, (a, b) in enumerate(parts, 1):
                f.seek(a)
                f.write(block(client, number, a, b))
                if i % 10 == 0 or i == len(parts):
                    print(number, i, len(parts), flush=True)
    data = digest(tmp, number)
    if HASHES.exists() and data != json.loads(HASHES.read_bytes())[number]:
        raise ValueError("changed public data")
    tmp.rename(file)
    return data


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    values = [(fetch(i) if args.fetch else digest(path(i), i)) for i in range(len(LAYOUT))]
    print(json.dumps(values, indent=2))
    if HASHES.exists() and values != json.loads(HASHES.read_bytes()):
        raise ValueError("changed public snapshot")
