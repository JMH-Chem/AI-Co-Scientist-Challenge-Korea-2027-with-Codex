#!/usr/bin/env bash
# One clean inference run for the strict transfer study. The shell reads
# the registered hashes and verifies just the two simulation input files.
set -euo pipefail
root=$(realpath "${1:?verified experiment directory with jdb and xdb}")
tag=${2:?j or x}
draw=${3:?registered draw.sha256 digest}
workers=${4:-1}
repo=$(cd "$(dirname "$0")/.." && pwd)
case "$tag" in j|x) ;; *) exit 2 ;; esac
[[ "$workers" =~ ^[1-9][0-9]*$ && "$draw" =~ ^[a-f0-9]{64}$ ]] || exit 2
cd "$root/novelty"
printf '%s  draw.sha256\n' "$draw" | sha256sum --quiet --check -
input_records=$(grep -E '^[a-f0-9]{64}  inputs/(samples[.]json|profiles[.]npz)$' draw.sha256)
[[ $(wc -l <<<"$input_records") -eq 2 ]] || exit 2
sha256sum --quiet --check - <<<"$input_records"
# Keep synthetic source labels, scores and other runs outside the inference tree.
bash "$repo/scripts/transfer_bank.sh" "$root/${tag}db" . "$tag"
if [[ "$tag" == j ]]; then
    mkdir precision
    cp "$root"/precision/{donor-mask.bin,anrl.json} precision/
fi
native=$(python -c 'import pathlib,pxrd_cpu; print(pathlib.Path(pxrd_cpu.__file__).resolve().parent)')
work=$(python -c 'import sys; print(sys.prefix)')
cd "$tag"
mkdir guard
cp "$repo/scripts/replay_observer.py" guard/sitecustomize.py
allow="$PWD:$root/novelty/inputs:$native:$work"
for train in train1.jsonl train-missing.jsonl split/train.json frequency.json donor75.json donor-mask.bin; do
    allow+=":$root/precision/$train"
done
if [[ "$tag" == x ]]; then
    allow+=":$root/x-additions.sha256"
else
    allow+=":$root/novelty/precision/anrl.json:$root/novelty/precision/donor-mask.bin"
fi
export PXRD_AUDIT_SCOPE="$root" PXRD_AUDIT_ALLOW="$allow" PXRD_MAP_PARTS=1
export PYTHONPATH="$PWD/guard:$PYTHONPATH" PYTHONSAFEPATH=1
bash "$repo/scripts/replay_window.sh" "$root" ../inputs "$tag" "$root/precision/donor-mask.bin" "$workers"
if [[ "$tag" == j ]]; then
    bash "$repo/scripts/pool_study.sh" predict j "$workers" prepare
    bash "$repo/scripts/pool_study.sh" predict j "$workers" protect
    bash "$repo/scripts/reconsider_study.sh" predict j "$workers"
fi
