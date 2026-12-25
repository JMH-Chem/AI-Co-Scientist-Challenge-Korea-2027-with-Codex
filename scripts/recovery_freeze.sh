#!/usr/bin/env bash
# Freeze held-out predictions in the current bank, without any reference inputs.
# The training and score directories must be separate from the repository.
set -euo pipefail
training=$(realpath "${1:?training folder}")
base=${2:?database experiment tag}
case "$base" in
    af) full=af1;;
    n|extended|j|k|l|x) full="$base";;
    *) echo 'Specify af, n, extended, j, k, l or x' >&2; exit 2;;
esac
test -f "$full.jsonl"
test -f "$full-pred.jsonl"
for stem in scale spectral sr; do
    test -f "$stem-$base.jsonl"
    test -f "$stem-$base-pred.jsonl"
    test -f "$stem-$base-pred.probs"
done
python -m pxrd.refit.robust "$training/train1.jsonl" "$training/train-missing.jsonl" \
    "$training/split/train.json" \
    --predict "scale-$base.jsonl" "scale-$base-pred.probs" "q-$base.jsonl" \
    --predict "sr-$base.jsonl" "sr-$base-pred.probs" "rq-$base.jsonl"
if [[ "$base" == af ]]; then
    python -m pxrd.refit.freeze scale-af.jsonl scale-af-pred.jsonl afs
    python -m pxrd.refit.freeze spectral-af.jsonl spectral-af-pred.jsonl afr
else
    python -m pxrd.refit.freeze "$full.jsonl" "$full-pred.jsonl" "$base"
fi
python -m pxrd.refit.freeze "scale-$base.jsonl" "q-$base.jsonl" "${base}q" --methods gated
python -m pxrd.refit.freeze "sr-$base.jsonl" "rq-$base.jsonl" "${base}rq" --methods gated
