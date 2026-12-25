#!/usr/bin/env bash
# Generate three compatible predictions from a frozen RM fit on one bank.
set -euo pipefail
db=${1:?bank tag}
jobs=${2:-2}
case "$db" in
    af|n|extended|j|k|l|x) ;;
    *) echo 'Specify af, n, extended, j, k, l or x' >&2; exit 2;;
esac
sha256sum --quiet --check "runs/${db}rm.sha256"
inputs=pxrd-challenge/inputs
fit="rm-$db.jsonl"
pick="rm-$db-final.jsonl"
python -m pxrd.refit.contrast "$inputs" "$fit" "$pick" "f-$db.jsonl" "f-$db-pred.jsonl" \
    --method gated --workers "$jobs"
python -m pxrd.refit.freeze "f-$db.jsonl" "f-$db-pred.jsonl" "${db}f" --methods contrast_wls
python -m pxrd.prototypes.complete "$inputs" "$fit" "$pick" "cubic-$db.jsonl" --workers "$jobs"
python -m pxrd.prototypes.freeze "cubic-$db.jsonl" --tag "${db}c"
python -m pxrd.prototypes.freeze "cubic-$db.jsonl" --tag "${db}fc" \
    --fallback "f-$db.jsonl" "f-$db-pred.jsonl"
for suffix in f c fc; do
    sha256sum --quiet --check "runs/$db$suffix.sha256"
    sha256sum "runs/$db$suffix.sha256"
done
