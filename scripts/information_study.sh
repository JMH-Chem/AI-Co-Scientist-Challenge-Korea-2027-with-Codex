#!/usr/bin/env bash
# Append a small set of jointly normalised weak-phase hypotheses at fixed FB depth.
set -euo pipefail
bank=$1
part=$2
jobs=${3:-1}
case "$part" in tune|test) ;; *) exit 2;; esac
case "$bank" in
    simplex|faint)
        prev="$bank/$part-run/f"
        sha256sum --quiet --check "$bank/$part-run/frozen.sha256";;
    split) prev="fit-$part-nominal-base" ;;
    separate) prev="fit-$part-nominal" ;;
    *) exit 2 ;;
esac
sha256sum --quiet --check "balance-$bank-$part/frozen.sha256"
folder="information-$bank-$part"
mkdir "$folder"
python -W ignore -m pxrd.refit.information "$bank/$part" "$prev.jsonl" "$prev-pred.jsonl" \
    "balance-$bank-$part/choices.jsonl" frequency.json "$folder/fits.jsonl" \
    "$folder/choices.jsonl" --workers "$jobs"
sha256sum "$prev.jsonl" "$prev-pred.jsonl" "$folder/fits.jsonl" "$folder/choices.jsonl" \
    "balance-$bank-$part/choices.jsonl" frequency.json > "$folder/frozen.sha256"
sha256sum --quiet --check "$folder/frozen.sha256"
python -W ignore -m pxrd.refit.paired "$bank/$part.json" "$folder/fits.jsonl" \
    --arm fb "$folder/choices.jsonl" balanced --arm fi "$folder/choices.jsonl" informed \
    --workers "$jobs" > "$folder/paired.json"
