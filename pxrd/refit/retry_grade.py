"""Regrade the original retry or feature controls under an isolated scoring interpreter.

Pinned ledger blocks are used only to verify the new outputs.
Neither old scores nor any development answers are stored in the input ZIP.
"""

import argparse
import hashlib
import io
import json
import os
import subprocess
import tempfile
import zipfile
from pathlib import Path

from pxrd.refit.retry_pack import ARMS, CONTROLS, member, validate

ARCHIVE = "36396cb023208a831ac7922da785abb04de5d2bbf43ec7a3cd67e1aa373544ad"
OFFICIAL = "fd340ff524320a5d2e6aad587dec7a0e18d43f39e3e71bb3224dfcee6e371d3f"
LEDGER = "e02083c7e671a1e3e31f39aa4896541212e32de51dec1857476c066a85be4d28"

CONTROL_ARCHIVE = "4c1179a2e802cdc47b86e3b8c8f913521bced2b550c6667ced0349029f6959b8"
CONTROL_LEDGER = "9a8fd6afb6b12d40d744b1be6b4b1e83bfb6fe6665c1a6dda8149a5d0adfff79"


def file_hash(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def expected(*, features=False):
    path = Path(__file__).resolve().parents[2] / "docs" / "official-scores.tsv"
    methods, start, pin = (CONTROLS, 111, CONTROL_LEDGER) if features else (ARMS, 0, LEDGER)
    prefix = path.read_text().splitlines()[start : start + len(methods)]
    raw = ("\n".join(prefix) + "\n").encode()
    if hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError("changed score registry block")
    entries = [row.split("\t") for row in prefix]
    if tuple(row[-1] for row in entries) != methods:
        raise ValueError("wrong comparison order")
    return {name: digest for digest, _, name in entries}


def extract(packed, name, destination, *, methods=ARMS):
    if name not in methods or packed.namelist() != list(map(member, methods)):
        raise ValueError("unexpected set of submissions")
    with zipfile.ZipFile(io.BytesIO(packed.read(member(name)))) as inner:
        validate(inner)
        inner.extractall(destination)


def result(path, pin):
    if file_hash(path) != pin:
        raise ValueError("official result differs from the frozen comparison")
    score = json.loads(path.read_bytes())
    if (
        score["total"] != len(score["samples"])
        or score["total"] != 2000
        or score["correct"] != sum(score["samples"].values())
        or score["correct"] != sum(row["correct"] for row in score["by_phase_count"].values())
    ):
        raise ValueError("inconsistent official result")
    return score["correct"]


def run(archive, dev, interpreter, out, arms, *, features=False):
    methods, pin = (CONTROLS, CONTROL_ARCHIVE) if features else (ARMS, ARCHIVE)
    if len(set(arms)) != len(arms) or not arms or not set(arms) <= set(methods):
        raise ValueError("expected distinct registered methods")
    if file_hash(archive) != pin or file_hash(dev / "SHA256SUMS-val") != OFFICIAL:
        raise ValueError("unregistered package")
    if not interpreter.is_file() or out.exists() or out.is_symlink():
        raise ValueError("expected score interpreter and a new output folder")
    subprocess.run(["sha256sum", "--quiet", "--check", "SHA256SUMS-val"], check=True, cwd=dev)
    pins = expected(features=features)
    out.mkdir(mode=0o700)
    env = dict(os.environ)
    for key in ("PYTHONHOME", "PYTHONPATH"):
        env.pop(key, None)
    env.update(
        OPENBLAS_NUM_THREADS="1",
        OMP_NUM_THREADS="1",
        MKL_NUM_THREADS="1",
        XDG_CACHE_HOME=str(out / "cache"),
        MPLCONFIGDIR=str(out / "cache"),
    )
    with zipfile.ZipFile(archive) as packed:
        for name in arms:
            path = out / (name + ".json")
            log = out / (name + ".log")
            with tempfile.TemporaryDirectory(dir=out) as submitted:
                extract(packed, name, submitted, methods=methods)
                with path.open("xb") as report, log.open("xb") as warnings:
                    subprocess.run(
                        [str(interpreter), "-I", str(dev / "score_submission.py"), submitted],
                        cwd=out,
                        env=env,
                        stdout=report,
                        stderr=warnings,
                        check=True,
                    )
            hits = result(path, pins[name])
            print(name, f"{hits}/2000", f"{hits / 2000:.2%}", pins[name], flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for item in ("archive", "dev", "interpreter", "output"):
        p.add_argument(item, type=Path)
    p.add_argument("--features", action="store_true", help="D0, C40 and C0 control archive")
    p.add_argument("--only", nargs="+", choices=(*ARMS, *CONTROLS))
    args = p.parse_args()
    # Preserve the virtualenv executable's symlink to the base interpreter.
    run(
        args.archive,
        args.dev.resolve(strict=True),
        args.interpreter.absolute(),
        args.output.absolute(),
        args.only or (CONTROLS if args.features else ARMS),
        features=args.features,
    )
