#!/usr/bin/env bash
# Reproduce the FB near ties from the observation only. No expected structures,
# scoring flags or prior diagnostics enter the feature table.
set -euo pipefail
bank=${1:?n or j}
jobs=${2:-1}
case "$bank" in n|j) ;; *) exit 2 ;; esac
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || exit 2
for stage in f fb window; do
    sha256sum --quiet --check "runs/$bank$stage.sha256"
done
frequency=../precision/frequency.json
expected=226aeced74b114ae5bd01fc48d64e865a421e75040b1f14ca8bbf29def09adfe
printf '%s  %s\n' "$expected" "$frequency" | sha256sum --quiet --check -
out="nearby-$bank"
mkdir "$out"
sha256sum "runs/$bank"{f,fb,window}.sha256 "f-$bank.jsonl" "f-$bank-pred.jsonl" \
    "balance-$bank.jsonl" "window-$bank/final.jsonl" "$frequency" >"$out/frozen.sha256"
python -W ignore -m pxrd.refit.choice pxrd-challenge/inputs "f-$bank.jsonl" \
    "f-$bank-pred.jsonl" "$frequency" "$out/features.jsonl" --compare "balance-$bank.jsonl" \
    --arm balanced --workers "$jobs"
sha256sum "$out/features.jsonl" >>"$out/frozen.sha256"
sha256sum --quiet --check "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
