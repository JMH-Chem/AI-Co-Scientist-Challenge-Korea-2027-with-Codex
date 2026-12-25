#!/usr/bin/env bash
# Input-only J prediction on the frozen paired exposure panel.
set -euo pipefail
umask 077
root=$(realpath -e -- "${1:?path with jdb, precision and weakpairs}")
draw=${2:?pinned SHA-256 for draw.sha256}
workers=${3:-2}
repo=$(cd "$(dirname "$0")/.." && pwd -P)
[[ "$workers" =~ ^[1-9][0-9]*$ && "$draw" =~ ^[a-f0-9]{64}$ ]] || exit 2
cd "$root/weakpairs"
for entry in j precision frozen.json score.json; do
    [[ ! -e "$entry" && ! -L "$entry" ]] || exit 2
done
printf '%s  draw.sha256\n' "$draw" | sha256sum --check --quiet -
inputs=$(grep -E '^[a-f0-9]{64}  inputs/(samples[.]json|profiles[.]npz)$' draw.sha256)
[[ $(wc -l <<<"$inputs") -eq 2 ]] || exit 2
sha256sum --check --quiet - <<<"$inputs"
printf '%s  %s\n' 4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb \
    "$root/jdb/union.sha256" | sha256sum --quiet --check -
bash "$repo/scripts/transfer_bank.sh" "$root/jdb" . j
mkdir precision
for item in donor-mask.bin anrl.json alex.json ordered.json axis-templates.json variants.json; do
    ln -- "$(realpath "$root/precision/$item")" precision/
done
sha256sum --check --quiet "$repo/docs/reindex-inputs.sha256"
printf '%s  %s\n' 55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3 \
    precision/variants.json | sha256sum --quiet --check -
native=$(python -c 'import pathlib,pxrd_rings; print(pathlib.Path(pxrd_rings.__file__).resolve().parent)')
work=$(python -c 'import sys; print(sys.prefix)')
cd j
mkdir guard
cp "$repo/scripts/replay_observer.py" guard/sitecustomize.py
allow="$PWD:$root/weakpairs/inputs:$root/weakpairs/precision:$native:$work"
for item in train1.jsonl train-missing.jsonl split/train.json frequency.json donor75.json donor-mask.bin; do
    allow+=":$root/precision/$item"
done
export PXRD_AUDIT_SCOPE="$root" PXRD_AUDIT_ALLOW="$allow" PXRD_MAP_PARTS=1
export PYTHONPATH="$PWD/guard:$native:$repo" PYTHONSAFEPATH=1 PYTHONDONTWRITEBYTECODE=1
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
stage() {
    local label=$1
    shift
    bash "$@" 2>&1 | tee "../$label.log"
    grep -q PXRD_AUDIT_ACTIVE "../$label.log"
    if grep -Eq 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' "../$label.log"; then exit 2; fi
}
stage window "$repo/scripts/replay_window.sh" "$root" ../inputs j "$root/precision/donor-mask.bin" "$workers"
stage candidates "$repo/scripts/pool_study.sh" predict j "$workers" prepare
stage protected "$repo/scripts/pool_study.sh" predict j "$workers" protect
stage reconsider "$repo/scripts/reconsider_study.sh" predict j "$workers"
stage reindex "$repo/scripts/joint_study.sh" predict j "$workers" reindex
stage variants "$repo/scripts/joint_study.sh" predict j "$workers" variants
[[ $(realpath pxrd-challenge/inputs) == "$root/weakpairs/inputs" ]] || exit 2
[[ ! -e pxrd-challenge/reference && ! -L pxrd-challenge/reference ]] || exit 2
sha256sum --check --quiet - <<<"$(
    sed "s|  inputs/|  ../inputs/|g" <<<"$inputs"
)"
python - <<'PY'
from pathlib import Path
import json
from pxrd.refit.transfer import bank_exports

arms = ("P", "RM", "F", "FB", "WINDOW", "VARIANTS")
evidence = bank_exports(Path.cwd(), "j", arms)
with Path("paired-exports.json").open("x") as f:
    json.dump(evidence, f, sort_keys=True)
PY
mv -n paired-exports.json ../frozen.json
sha256sum ../frozen.json
