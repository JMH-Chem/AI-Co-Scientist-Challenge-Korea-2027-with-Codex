"""Recreate the two optional local template archives with fixed member names and times."""

import argparse
import hashlib
import io
import subprocess
import tarfile
from pathlib import Path

INPUTS = {
    "variants": (
        "55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3",
        "bf336daabd32971106ab50312aa2ce2170be30f59636ea5d1bfed392555b83b4",
    ),
    "wyckoff": (
        "ba8c1f96d41fce5b82bf70ecb5e286fe719cf9cd079842c0b9aa34067b70f6bf",
        "216b2c06134ddd85aee69bf1f261839b78b9e44d1a8182ad6f5232bd0ac5f48c",
    ),
}


def template_tar(root, docs, name):
    hashes = INPUTS[name]
    members = [(root, f"precision/{name}.json"), (docs, f"{name}-sources.md")]
    buffer = io.BytesIO()
    with tarfile.open(fileobj=buffer, mode="w", format=tarfile.USTAR_FORMAT) as archive:
        for (folder, entry), expected in zip(members, hashes, strict=True):
            data = (folder / entry).read_bytes()
            if hashlib.sha256(data).hexdigest() != expected:
                raise ValueError(f"changed template or provenance file {entry}")
            info = tarfile.TarInfo(entry)
            info.size = len(data)
            archive.addfile(info, io.BytesIO(data))
    return buffer.getvalue()


def package(root, docs, name, target):
    if target.exists() or target.is_symlink():
        raise FileExistsError(target)
    source = template_tar(root, docs, name)
    packed = subprocess.run(
        ["zstd", "-q", "-T1", "-6", "-c"], input=source, stdout=subprocess.PIPE, check=True
    ).stdout
    check = subprocess.run(
        ["zstd", "-qdc"], input=packed, stdout=subprocess.PIPE, check=True
    ).stdout
    if check != source:
        raise ValueError("failed archive verification")
    with target.open("xb") as output:
        output.write(packed)
    if target.read_bytes() != packed:
        raise ValueError("archive changed after writing")
    return hashlib.sha256(packed).hexdigest()


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("name", choices=INPUTS)
    parser.add_argument("target", type=Path)
    args = parser.parse_args()
    docs = Path(__file__).resolve().parents[2] / "docs"
    print(package(Path.cwd(), docs, args.name, args.target), args.target)
