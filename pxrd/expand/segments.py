"""Optionally reuse the byte-identical line prefix of a validated public bank."""

import hashlib
import os
import shutil
from pathlib import Path

import numpy as np


def label(index):
    return f"sparse.part{index:04d}.bin"


def paths(folder):
    ordinary = folder / "sparse.bin"
    pieces = sorted(folder.glob("sparse.part*.bin"))
    if ordinary.is_file() and not pieces:
        return [ordinary]
    if (
        ordinary.exists()
        or len(pieces) < 2
        or [v.name for v in pieces] != [label(i) for i in range(len(pieces))]
        or any(not p.is_file() for p in pieces)
    ):
        raise ValueError("missing or ambiguous diffraction file")
    return pieces


def size(files):
    sizes = [p.stat().st_size for p in files]
    if not sizes or any(n % 6 for n in sizes):
        raise ValueError("truncated six-byte diffraction record")
    return sum(sizes)


def prepare(base, root, share):
    parts = paths(base)
    total = size(parts)
    if share:
        for i, path in enumerate(parts):
            (root / label(i)).symlink_to(os.path.relpath(path.resolve(), root.resolve()))
        return root / label(len(parts)), total
    out = root / "sparse.bin"
    with out.open("xb") as destination:
        for item in parts:
            with item.open("rb") as source:
                shutil.copyfileobj(source, destination, 2**20)
    if out.stat().st_size != total:
        raise ValueError("missing diffraction prefix")
    return out, 0


def logical_digest(files, limit=None):
    digest = hashlib.sha256()
    remaining = size(files) if limit is None else limit
    for p in files:
        with p.open("rb") as f:
            while remaining and (chunk := f.read(min(2**20, remaining))):
                digest.update(chunk)
                remaining -= len(chunk)
        if remaining == 0:
            break
    if remaining:
        raise ValueError("insufficient public lines")
    return digest.hexdigest()


def load(folder=Path("."), *, prefix_bytes=None):
    files = paths(folder)
    if prefix_bytes is not None:
        if not 0 < prefix_bytes <= size(files) or prefix_bytes % 6:
            raise ValueError("invalid diffraction prefix length")
        # A fixed donor catalogue can end exactly at the first segment.
        # Map it directly even in a bank augmented with later public shards.
        if prefix_bytes <= files[0].stat().st_size:
            return np.memmap(files[0], mode="r", dtype="u1", shape=(prefix_bytes,))
        return load(folder)[:prefix_bytes]
    if len(files) == 1:
        return np.memmap(files[0], mode="r", dtype="u1")
    # The native kernels accept a single contiguous buffer. Fill it once,
    # before the worker fork, and mark it read-only just like the memmap.
    data = np.empty(size(files), dtype="u1")
    offset = 0
    for path in files:
        length = path.stat().st_size
        with path.open("rb") as f:
            if f.readinto(memoryview(data)[offset : offset + length]) != length or f.read(1):
                raise ValueError("incomplete diffraction segment")
        offset += length
    if offset != len(data):
        raise ValueError("unexpected diffraction length")
    data.flags.writeable = False
    return data
