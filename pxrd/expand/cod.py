"""Read the cell and chemical metadata of a pinned Crystallography Open Database mirror.

Only public file byte ranges are requested. No observed material, chemical
composition, profile, identifier or reference enters a network request.
"""

import argparse
import hashlib
import io
import tempfile
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import requests

REVISION = "7d0b1c92860e8092ac469c6d3780f9666c305692"
URL = (
    "https://huggingface.co/datasets/LMucko/crystallography-open-database/resolve/"
    + REVISION
    + "/cod_full.parquet"
)
SIZE = 30397863592
FOOTER = 560190
DIGEST = "f6a6e0c03872b4e965aa08e713af7c827791c70859456fbb2bb6dba0a10bbeb4"
METADATA = "9ba575f4a22c7fded400f4129ad4439f82bef43e25f0f5dadc87f0705406e136"
FIELDS = (
    "file",
    "a",
    "b",
    "c",
    "alpha",
    "beta",
    "gamma",
    "vol",
    "sgNumber",
    "formula",
    "calcformula",
    "cellformula",
)


def get(client, start, end):
    """Inclusive start, exclusive end. Never fall back to a full 30 GB read."""
    if not 0 <= start < end <= SIZE or end - start > 2**21:
        raise ValueError("unexpected column range")
    for attempt in range(7):
        try:
            with client.get(
                URL, headers={"Range": f"bytes={start}-{end - 1}"}, timeout=(20, 60), stream=True
            ) as response:
                if response.status_code in (429, 500, 502, 503, 504):
                    raise OSError(f"HTTP {response.status_code}")
                if (
                    response.status_code != 206
                    or response.headers.get("Content-Range") != f"bytes {start}-{end - 1}/{SIZE}"
                ):
                    raise ValueError("missing or inconsistent byte-range support")
                data = response.content
                if len(data) != end - start:
                    raise OSError("incomplete byte range")
                return data
        except (requests.RequestException, OSError):
            if attempt == 6:
                raise
            time.sleep(2**attempt)


def interval(group):
    cols = [group.column(i) for i in range(group.num_columns)]
    selected = [v for v in cols if v.path_in_schema in FIELDS]
    if len(selected) != len(FIELDS):
        raise ValueError("unexpected metadata schema")
    offsets = [c.dictionary_page_offset or c.data_page_offset for c in selected]
    return min(offsets), max(n + c.total_compressed_size for n, c in zip(offsets, selected))


def cached(client, path, a, b):
    if path.is_file():
        data = path.read_bytes()
        if len(data) != b - a:
            raise ValueError("incomplete cached range")
        return data
    chunk = get(client, a, b)
    temporary = path.with_suffix(".partial")
    temporary.write_bytes(chunk)
    temporary.rename(path)
    return chunk


def download(directory):
    directory.mkdir(parents=True, exist_ok=True)
    output = directory / "metadata.parquet"
    if output.exists():
        raise FileExistsError(output)
    start = time.monotonic()
    with requests.Session() as client, tempfile.TemporaryFile(dir=directory) as stub:
        footer = cached(client, directory / "tail.bin", SIZE - FOOTER, SIZE)
        if hashlib.sha256(footer).hexdigest() != DIGEST:
            raise ValueError("parquet footer hash mismatch")
        info = pq.ParquetFile(io.BytesIO(b"PAR1" + footer))
        if info.num_row_groups != 54 or info.metadata.num_rows != 533486:
            raise ValueError("unexpected mirror size")
        # The temporary file contains sparse holes for unused CIF text.
        stub.write(b"PAR1")
        stub.seek(SIZE - FOOTER)
        stub.write(footer)
        digest = hashlib.sha256(footer)
        received = 0
        for j in range(info.num_row_groups):
            a, b = interval(info.metadata.row_group(j))
            chunk = cached(client, directory / f"meta-{j:02}.bin", a, b)
            stub.seek(a)
            stub.write(chunk)
            received += len(chunk)
            digest.update(chunk)
            if j % 10 == 0 or j == info.num_row_groups - 1:
                print(j + 1, received, round(time.monotonic() - start, 1), flush=True)
        if digest.hexdigest() != METADATA:
            raise ValueError("inconsistent metadata digest")
        print("ranges SHA256", digest.hexdigest(), flush=True)
        stub.flush()
        stub.seek(0)
        data = pq.ParquetFile(stub).read(columns=FIELDS, use_threads=False)
    ids = data["file"]
    if ids.null_count or len(ids.unique()) != len(ids):
        raise ValueError("expected unique public IDs")
    temp = output.with_suffix(".partial")
    pq.write_table(pa.table(data), temp, compression="zstd")
    temp.rename(output)
    print(output, data.num_rows, output.stat().st_size)


def revisions(directory):
    """Read the COD SVN revision of each public file from the same metadata snapshot."""
    footer = (directory / "tail.bin").read_bytes()
    if hashlib.sha256(footer).hexdigest() != DIGEST:
        raise ValueError("unexpected snapshot")
    digest = hashlib.sha256(footer)
    with requests.Session() as client, tempfile.TemporaryFile(dir=directory) as stub:
        stub.write(b"PAR1")
        stub.seek(SIZE - FOOTER)
        stub.write(footer)
        stub.flush()
        stub.seek(0)
        info = pq.ParquetFile(stub)
        for i in range(info.num_row_groups):
            group = info.metadata.row_group(i)
            col = group.column(info.schema.names.index("svnrevision"))
            a = col.dictionary_page_offset or col.data_page_offset
            blob = cached(client, directory / f"svn-{i}-70.bin", a, a + col.total_compressed_size)
            stub.seek(a)
            stub.write(blob)
            digest.update(blob)
        if digest.hexdigest() != "9d633ce3cf8b2aad1ac0143b3a5cf38f5e4731644a3789a73cbbca9e13784bea":
            raise ValueError("COD revision digest mismatch")
        print("revision SHA256", digest.hexdigest(), flush=True)
        stub.flush()
        stub.seek(0)
        return info.read(columns=["svnrevision"], use_threads=False)["svnrevision"].to_pylist()


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("directory", type=Path)
    download(p.parse_args().directory)
