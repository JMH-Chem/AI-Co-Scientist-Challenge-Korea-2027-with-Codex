#!/usr/bin/env bash
# Apply a frozen other-observation correction. Only the last command has labels.
set -euo pipefail
bank=$1
part=$2
jobs=${3:-1}
case "$part" in tune|test) ;; *) exit 2;; esac
out="density-$bank-$part"
mkdir "$out"
case "$bank" in
    simplex|cohort)
        stem="$bank/$part-run/f"
        sha256sum --quiet --check "balance-$bank-$part/frozen.sha256"
        python -W ignore -m pxrd.refit.choice "$bank/$part" "$stem.jsonl" "$stem-pred.jsonl" \
            frequency.json "$out/features.jsonl" --compare "balance-$bank-$part/choices.jsonl" \
            --workers "$jobs"
        features="$out/features.jsonl";;
    split|separate|faint)
        sha256sum --quiet --check "choice/$part.sha256"
        features="choice/$bank-$part.jsonl"
        case "$bank" in
            split) stem="fit-$part-nominal-base";;
            separate) stem="fit-$part-nominal";;
            faint) stem="faint/$part-run/f";;
        esac;;
    *) exit 2;;
esac
python -m pxrd.refit.density "$features" "$out/decision.jsonl"
sha256sum "$out/decision.jsonl" "$stem.jsonl" "$features" > "$out/frozen.sha256"
sha256sum --quiet --check "$out/frozen.sha256"
python -W ignore -m pxrd.refit.paired "$bank/$part.json" "$stem.jsonl" \
    --arm balanced "$out/decision.jsonl" balanced --arm density "$out/decision.jsonl" density \
    --workers "$jobs" > "$out/paired.json"
