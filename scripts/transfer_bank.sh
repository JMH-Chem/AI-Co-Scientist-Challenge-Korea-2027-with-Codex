#!/usr/bin/env bash
# Prepare an isolated synthetic inference directory without copying earlier predictions.
set -euo pipefail
catalogue=$(realpath "${1:?existing catalogue}")
root=$(realpath "${2:?prospective synthetic folder}")
tag=${3:?n, j, k or x}
case "$tag" in n|j|k|x) ;; *) exit 2 ;; esac
test -s "$root/inputs/profiles.npz" && test -s "$root/inputs/samples.json"
test ! -e "$root/$tag"
# Only immutable bank files. Links require one filesystem.
python - "$catalogue" "$root" "$tag" <<'PY'
from pathlib import Path
import sys
from pxrd.expand.append import checked_files

source, folder = map(Path, sys.argv[1:3])
tag = sys.argv[3]
expected = list(checked_files(source))
records = (source / "union.sha256").read_text().splitlines()
names = [r.split("  ", 1)[1] for r in records]
if names != expected or any(Path(name).name != name for name in names):
    raise ValueError("unexpected catalogue manifest")
dest = folder / tag
dest.mkdir()
for name in ["union.sha256", *expected]:
    (dest / name).hardlink_to((source / name).resolve(strict=True))
PY
# Run replay_window.sh from the new directory. It verifies the bank and data manifests.
