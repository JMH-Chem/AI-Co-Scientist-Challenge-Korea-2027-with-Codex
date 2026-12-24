#!/usr/bin/env bash
# Generate independent profiles and fit fixed methods. Keep labels out of the fit.
set -euo pipefail
part=${1:?Use tune or test}
workers=${2:-2}
case "$part" in
    tune|test) ;;
    *) echo "Use tune or test" >&2; exit 2;;
esac
base="other-$part"
python -m pxrd.refit.independent split separate "$part" --workers "$workers"
python -m pxrd.refit.run "separate/$part" "$base-p.jsonl" --workers "$workers" --retain
python -m pxrd.refit.spectral "separate/$part" "$base-p.jsonl" "$base-r.jsonl" --workers "$workers"
for condition in p r; do
    python -m pxrd.refit.select train1.jsonl split/train.json "$base-$condition.jsonl" \
        "$base-$condition-pred.jsonl"
done
