#!/usr/bin/env bash
# Compare only the registered weak-phase selection at the unchanged F depth.
set -euo pipefail
db=${1:?DB tag}
frequency=${2:?frozen public frequency file}
jobs=${3:-2}
case "$db" in
    af|n|extended|j|k|l|x) ;;
    *) echo "Expected af, n, extended, j, k, l or x" >&2; exit 2;;
esac
expected=226aeced74b114ae5bd01fc48d64e865a421e75040b1f14ca8bbf29def09adfe
printf '%s  %s\n' "$expected" "$frequency" | sha256sum --quiet --check -
for arm in f fca;do sha256sum --quiet --check "runs/$db$arm.sha256";done
python -W ignore -m pxrd.refit.balance pxrd-challenge/inputs "f-$db.jsonl" "f-$db-pred.jsonl" \
    "$frequency" "balance-$db.jsonl" --workers "$jobs" --keep blend_mild_pool
python -m pxrd.refit.freeze "f-$db.jsonl" "balance-$db.jsonl" "${db}fb" --methods balanced
python -m pxrd.prototypes.freeze "cubic-$db.jsonl" "axial-$db.jsonl" --tag "${db}fbca" \
    --fallback "f-$db.jsonl" "balance-$db.jsonl" --method balanced
for arm in fb fbca; do
    sha256sum --quiet --check "runs/$db$arm.sha256"
    sha256sum "runs/$db$arm.sha256"
done
python -m pxrd.refit.changes runs/"$db"{f_contrast_wls,fca,fb_balanced,fbca} > "balance-$db-changes.json"
