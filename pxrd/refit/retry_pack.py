"""Bundle the seven original development forecasts, without labels or scores.

Run from the original workspace with its pinned common freeze manifest.
Each member of the outer archive is a complete, standalone submission ZIP.
"""

import argparse
import hashlib
import json
import re
import tempfile
import zipfile
from pathlib import Path

from pxrd.refit import bundle

FREEZE = "0b51a105303f2de0d207a9548187c7b175af2e3f6f23b4914cbcaeb06177058c"
ARMS = ("A", "B40", "B80", "D40", "D80", "U80", "W80")


def member(arm):
    if arm not in ARMS:
        raise ValueError("unregistered method")
    return "pxrd-" + arm + "-dev.zip"


def source(arm):
    if arm not in ARMS:
        raise ValueError("unregistered method")
    return Path("runs") / ("physics" if arm == "A" else "retry_" + arm.lower())


def validate(archive, size=2000, phases=4026):
    records = json.loads(archive.read("predictions.json"))
    if (
        not isinstance(records, dict)
        or len(records) != size
        or any(
            not isinstance(files, list) or not 1 <= len(files) <= 4 for files in records.values()
        )
        or sum(map(len, records.values())) != phases
    ):
        raise ValueError("wrong number of predictions or phases")
    names = sorted({name for files in records.values() for name in files})
    if archive.namelist() != ["predictions.json", *names] or not all(
        re.fullmatch(r"cifs/union_[0-9]+\.cif", name) for name in names
    ):
        raise ValueError("unexpected or missing files")
    if archive.testzip() is not None:
        raise ValueError("corrupt prediction member")
    return tuple(sorted(records))


def pack(output):
    manifest = Path("runs/frozen.sha256")
    if hashlib.sha256(manifest.read_bytes()).hexdigest() != FREEZE:
        raise ValueError("unregistered A–W80 freeze")
    if output.exists() or output.is_symlink():
        raise FileExistsError(output)
    with tempfile.TemporaryDirectory(dir=output.parent) as scratch:
        stage = Path(scratch)
        result = stage / "forecasts.zip"
        ids = None
        with zipfile.ZipFile(result, "x", compression=zipfile.ZIP_STORED) as packed:
            for name in ARMS:
                path = stage / member(name)
                bundle.write(source(name), manifest, path)
                with zipfile.ZipFile(path) as item:
                    current = validate(item)
                if ids is not None and current != ids:
                    raise ValueError("sample identifiers disagree")
                ids = current
                info = zipfile.ZipInfo(path.name)
                info.external_attr = 0o100644 << 16
                packed.writestr(info, path.read_bytes())
        with zipfile.ZipFile(result) as packed:
            if packed.namelist() != list(map(member, ARMS)) or packed.testzip() is not None:
                raise ValueError("archive validation failed")
        output.hardlink_to(result)
    print(output, output.stat().st_size, hashlib.sha256(output.read_bytes()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    pack(p.parse_args().output)
