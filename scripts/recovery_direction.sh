#!/usr/bin/env bash
# Prepare and freeze the two symmetry-constrained comparisons. No reference path.
set -euo pipefail
training=$(realpath "${1:?training folder}")
tag=${2:?database tag}
workers=${3:-2}
case "$tag" in
    af|n|extended|j|k|l|x) ;;
    *) echo "Specify af, n, extended, j, k, l or x" >&2; exit 2;;
esac
qargs=()
for variant in m rm; do
    input=scale
    if [[ "$variant" == rm ]]; then input=sr; fi
    name="$variant-$tag"
    python -m pxrd.refit.elastic pxrd-challenge/inputs "$input-$tag.jsonl" "$name.jsonl" --cap 5 --workers "$workers"
    python -m pxrd.refit.select "$training/train1.jsonl" "$training/split/train.json" "$name.jsonl" "$name-pred.jsonl"
    qargs+=(--predict "$name.jsonl" "$name-pred.probs" "$name-final.jsonl")
done
python -m pxrd.refit.robust "$training/train1.jsonl" "$training/train-missing.jsonl" \
    "$training/split/train.json" "${qargs[@]}"
for variant in m rm; do
    name="$variant-$tag"
    python -m pxrd.refit.freeze "$name.jsonl" "$name-final.jsonl" "$tag$variant" --methods gated
    sha256sum --check --quiet "runs/$tag$variant.sha256"
    sha256sum "runs/$tag$variant.sha256"
done
