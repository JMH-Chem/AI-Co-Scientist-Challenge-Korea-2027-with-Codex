"""Freeze and validate the exact supplementary 3D sources of catalogue X.

A source list is registered once, after the synthetic inclusion decision.
Inference then uses only this manifest and the public files, never an
evaluation summary. Each name has exactly one database, metadata and lines.
"""

import argparse
import hashlib
import re
from pathlib import Path

CORE = (
    "mc3d_pbe_v1",
    "mc3d_pbesol_v1",
    "mc3d_pbesol_v2",
    "mp_relax",
    "mp25c",
    "nomad_extra",
    "nomad_oqmd",
    "lemat_oqmd",
)
OPTIONAL = ("nomad_mp", "vnomad", "vcollections")
MANIFEST = "x-additions.sha256"


def order(optional):
    if not set(optional) <= set(OPTIONAL) or len(set(optional)) != len(optional):
        raise ValueError("unknown or repeated supplementary source")
    return list(CORE) + [name for name in OPTIONAL if name in optional]


def register(folder, optional):
    lines = []
    for name in order(optional):
        for ext in ("db", "json", "lines"):
            rel = f"staging/{name}.{ext}"
            path = folder / rel
            if not path.is_file() or path.stat().st_size == 0:
                raise ValueError("missing public source file")
            with path.open("rb") as f:
                digest = hashlib.file_digest(f, "sha256").hexdigest()
            lines.append(f"{digest}  {rel}\n")
    with (folder / MANIFEST).open("x") as f:
        f.writelines(lines)


def sources(folder):
    files = []
    for row in (folder / MANIFEST).read_text().splitlines():
        match = re.fullmatch(r"([0-9a-f]{64})  staging/([a-z0-9_]+)\.(db|json|lines)", row)
        if not match:
            raise ValueError("invalid supplementary file record")
        files.append((match[2], match[3]))
    sequence = [name for name, ext in files if ext == "db"]
    target = order(sequence[len(CORE) :])
    if files != [(name, ext) for name in target for ext in ("db", "json", "lines")]:
        raise ValueError("incorrect public source order or incomplete manifest")
    return target


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--register", nargs="*", help="create the manifest with the listed additions")
    args = p.parse_args()
    if args.register is not None:
        register(args.folder, args.register)
    print(" ".join(sources(args.folder)))
