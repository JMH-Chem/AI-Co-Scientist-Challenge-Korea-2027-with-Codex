"""Export one frozen prediction set as a deterministic standalone ZIP."""

import argparse
import hashlib
import json
import re
import zipfile
from pathlib import Path


def write(folder, manifest, output):
    frozen = {}
    for line in manifest.read_text().splitlines():
        digest, name = line.split("  ", 1)
        path = Path(name)
        if path in frozen or not re.fullmatch(r"[a-f0-9]{64}", digest):
            raise ValueError("invalid freeze manifest")
        frozen[path] = digest

    def checked(name):
        path = folder / name
        if path not in frozen or path.is_symlink():
            raise ValueError("submission includes an unverified file")
        data = path.read_bytes()
        if hashlib.sha256(data).hexdigest() != frozen[path]:
            raise ValueError(f"frozen data changed: {name}")
        return data

    predictions = checked("predictions.json")
    references = json.loads(predictions)
    if not references or any(
        not isinstance(row, list) or not 1 <= len(row) <= 4 for row in references.values()
    ):
        raise ValueError("invalid predictions")
    paths = sorted({s for row in references.values() for s in row})
    if any(not re.fullmatch(r"cifs/[a-zA-Z0-9_-]+\.cif", name) for name in paths):
        raise ValueError("expected simple relative CIF paths")
    sources = ["predictions.json", *paths]
    if {folder / p for p in sources} != {path for path in frozen if folder in path.parents}:
        raise ValueError("unused or missing frozen files")
    temporary = output.with_suffix(output.suffix + ".partial")
    if output.exists():
        raise FileExistsError(output)
    with zipfile.ZipFile(temporary, "x", compression=zipfile.ZIP_DEFLATED) as archive:
        for name in sources:
            info = zipfile.ZipInfo(name)
            info.external_attr = 0o100644 << 16
            archive.writestr(
                info, checked(name), compress_type=zipfile.ZIP_DEFLATED, compresslevel=7
            )
    with zipfile.ZipFile(temporary) as archive:
        if archive.namelist() != sources or archive.testzip() is not None:
            raise ValueError("export integrity failure")
    temporary.rename(output)
    print(output, len(references), len(paths), hashlib.sha256(output.read_bytes()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("manifest", type=Path)
    p.add_argument("output", type=Path)
    a = p.parse_args()
    write(a.folder, a.manifest, a.output)
