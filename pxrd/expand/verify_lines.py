"""Cross-check a contiguous public line file against a shared-prefix layout."""

import argparse
import hashlib
import json
import shutil
import tempfile
from pathlib import Path

import numpy as np
import pxrd_cpu

from pxrd.expand import segments
from pxrd.expand.sparse import INDEX


def verify(base, extended):
    original = extended / "sparse.bin"
    before = segments.paths(base)
    nbytes = segments.size(before)
    if not original.is_file() or original.stat().st_size < nbytes:
        raise ValueError("expected a contiguous extension")
    spans = np.memmap(extended / "spans.bin", mode="r", dtype=INDEX)
    offsets = np.column_stack([spans["offset"], spans["size"]])
    if offsets[-1, 0] + 6 * offsets[-1, 1] != original.stat().st_size:
        raise ValueError("incorrect size")
    old = np.memmap(base / "spans.bin", mode="r", dtype=INDEX)
    if not np.array_equal(spans[: len(old)], old):
        raise ValueError("changed public row offsets")
    with tempfile.TemporaryDirectory(dir=extended) as root:
        folder = Path(root)
        tail, at = segments.prepare(base, folder, True)
        with original.open("rb") as src, tail.open("xb") as dst:
            src.seek(at)
            shutil.copyfileobj(src, dst, 2**20)
        shared = segments.load(folder)
        full = segments.load(extended)
        digest = hashlib.sha256(shared).hexdigest()
        if digest != hashlib.sha256(full).hexdigest():
            raise ValueError("different line records")
        query = np.random.default_rng(20411515).standard_normal(4251).astype("f")
        a = pxrd_cpu.dots(shared, offsets, query)
        b = pxrd_cpu.dots(full, offsets, query)
        if not np.isfinite(a).all() or not np.array_equal(a, b):
            raise ValueError("different diffraction scores")
        return dict(
            rows=len(a),
            lines=len(shared) // 6,
            bytes_reused=nbytes,
            bytes_added=tail.stat().st_size,
            lines_sha256=digest,
            scores_sha256=hashlib.sha256(a).hexdigest(),
        )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base", type=Path)
    parser.add_argument("extended", type=Path)
    args = parser.parse_args()
    print(json.dumps(verify(args.base, args.extended), indent=2))
