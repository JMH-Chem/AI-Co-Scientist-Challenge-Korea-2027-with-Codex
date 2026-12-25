#!/usr/bin/env bash
# Run from a new bank with only pxrd-challenge/inputs linked. Keep the
# original scoring package outside this folder. No reference files are read.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
training=$(realpath "${1:?training directory}")
tag=${2:?tag}
workers=${3:-2}
case "$tag" in
    n|extended|j|k|l|x) ;;
    *) echo 'Specify n, extended, j, k, l or x' >&2; exit 2;;
esac
inputs=pxrd-challenge/inputs
test -s "$inputs/profiles.npz"
sha256sum --check --quiet union.sha256
python -m pxrd.refit.run "$inputs" "$tag.jsonl" --retain --workers "$workers"
python -m pxrd.refit.rescue "$inputs" "$tag.jsonl" "scale-$tag.jsonl" --workers "$workers"
python -m pxrd.refit.spectral "$inputs" "$tag.jsonl" "spectral-$tag.jsonl" --workers "$workers"
python -m pxrd.refit.rescue "$inputs" "spectral-$tag.jsonl" "sr-$tag.jsonl" --workers "$workers"
for name in "$tag" "scale-$tag" "spectral-$tag" "sr-$tag"; do
    python -m pxrd.refit.select "$training/train1.jsonl" "$training/split/train.json" \
        "$name.jsonl" "$name-pred.jsonl"
done
bash "$root/recovery_freeze.sh" "$training" "$tag"
bash "$root/recovery_direction.sh" "$training" "$tag" "$workers"
