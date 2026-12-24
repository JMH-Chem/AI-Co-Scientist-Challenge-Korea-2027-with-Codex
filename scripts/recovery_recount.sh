#!/usr/bin/env bash
# Check the original fits on the very same subset before replacing the
# analogue fallback. Train both count classifiers solely on synthetic data.
set -euo pipefail
training=$(realpath "${1:?synthetic training directory}")
tag=${2:?database tag}
jobs=${3:-2}
case "$tag" in
    af|n|extended|j) ;;
    *) echo 'Specify af, n, extended or j' >&2; exit 2;;
esac
f="recount-$tag"
sha256sum --check --quiet "runs/${tag}rm.sha256"
python -m pxrd.refit.recount pxrd-challenge/inputs "rm-$tag.jsonl" --control --workers "$jobs"
python -m pxrd.refit.recount pxrd-challenge/inputs "rm-$tag.jsonl" --output "$f.jsonl" --workers "$jobs"
python -m pxrd.refit.select "$training/train1.jsonl" "$training/split/train.json" "$f.jsonl" "$f-pred.jsonl"
python -m pxrd.refit.robust "$training/train1.jsonl" "$training/train-missing.jsonl" \
    "$training/split/train.json" --predict "$f.jsonl" "$f-pred.probs" "$f-final.jsonl"
python -m pxrd.refit.freeze "$f.jsonl" "$f-final.jsonl" "${tag}rc" --methods gated
sha256sum --check --quiet "runs/${tag}rc.sha256"
