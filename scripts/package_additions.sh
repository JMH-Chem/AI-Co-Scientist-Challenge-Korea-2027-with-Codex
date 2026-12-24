#!/usr/bin/env bash
# Pack only the staged public increments and synthetic training intermediates.
# No challenge input, reference, predictions, result files, binaries or secrets.
set -euo pipefail
version=${1:?af, n, extended or j}
output=$(realpath -m "${2:?new .tar.zst archive}")
manifest=additions.sha256
if [[ "$version" == j ]]; then manifest=j-additions.sha256; fi
test ! -e "$output" && test ! -e "$manifest" || exit 2
names=(aflow1)
case "$version" in
    af) ;;
    n|extended) names+=(nomad_final alex_ps alex_scan mp26c) ;;
    j) names=(nomad_stages nomad_xml nomad_second) ;;
    *) exit 2;;
esac
if [[ "$version" == extended ]]; then names+=(oqmd21 jarvis25 cod_exp); fi
files=(precision/train1.jsonl precision/train-missing.jsonl precision/split/train.json
       precision/lattice.txt precision/donor75.json)
if [[ "$version" == j ]]; then
    # Distribute only the incremental public shards. The main archive
    # already contains all eight earlier shards and the training files.
    [[ ${3:-basic} == basic ]] || exit 2
    sha256sum --quiet --check additions.sha256
    files=()
elif [[ ${3:-basic} == research ]]; then
    # Fixed public statistics and anonymous prototypes. Do not use globs here.
    printf '%s  %s\n' \
        226aeced74b114ae5bd01fc48d64e865a421e75040b1f14ca8bbf29def09adfe precision/frequency.json \
        fe38afe6696f9645ddad6e5f38ebff66cfdbca0915e51c9dae94a0348e21b3a7 precision/diverse150.json |
        sha256sum --quiet --check -
    files+=(precision/frequency.json precision/diverse150.json)
elif [[ ${3:-basic} != basic ]]; then
    echo "Expected basic or research" >&2
    exit 2
fi
for name in "${names[@]}"; do
    files+=("staging/$name.db" "staging/$name.json" "staging/$name.lines")
done
for file in "${files[@]}"; do
    test -s "$file" && test ! -L "$file" || { echo "Expected regular file $file" >&2; exit 2; }
done
sha256sum "${files[@]}" > "$manifest"
tar -I 'zstd -q -3 -T1' --mtime='2026-12-25 00:00:00Z' --owner=0 --group=0 --numeric-owner \
    --mode='u=rw,go=' -cf "$output" "$manifest" "${files[@]}"
python - "$output" "$manifest" <<'PY'
import hashlib
from pathlib import Path
import subprocess
import sys
import tarfile

manifest = Path(sys.argv[2])
expected = {path: value for value, path in
            (s.split("  ", 1) for s in manifest.read_text().splitlines())}
expected[manifest.name] = hashlib.sha256(manifest.read_bytes()).hexdigest()
with subprocess.Popen(["zstd","-dqc",sys.argv[1]], stdout=subprocess.PIPE) as process:
    with tarfile.open(fileobj=process.stdout, mode="r|") as archive:
        for member in archive:
            if member.name not in expected or not member.isfile():
                raise ValueError("unexpected archive contents")
            data = archive.extractfile(member)
            h = hashlib.sha256()
            while block := data.read(1024*1024):
                h.update(block)
            if h.hexdigest() != expected.pop(member.name):
                raise ValueError("archive integrity check failed")
    while process.stdout.read(1024*1024):
        pass
    if process.wait() or expected:
        raise ValueError("archive is incomplete")
PY
sha256sum --quiet --check "$manifest"
sha256sum "$manifest" "$output"
