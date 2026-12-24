#!/usr/bin/env bash
# Preserve the F phase count. Only the synthetic validation winner is exported.
set -euo pipefail
db=${1:?af, n or extended}
jobs=${2:-1}
case "$db" in af|n|extended) ;; *) exit 2;; esac
sha256sum --quiet --check "runs/${db}f.sha256"
python -W ignore -m pxrd.refit.pairs pxrd-challenge/inputs "f-$db.jsonl" "f-$db-pred.jsonl" \
    "pairs-$db.jsonl" "pairs-$db-pred.jsonl" --workers "$jobs" --wls-only
python -m pxrd.refit.freeze "pairs-$db.jsonl" "pairs-$db-pred.jsonl" "${db}fj" --methods joint_wls
sha256sum --quiet --check "runs/${db}fj.sha256"
python -m pxrd.refit.changes "runs/${db}f_contrast_wls" "runs/${db}fj_joint_wls" > "pairs-$db-changes.json"
