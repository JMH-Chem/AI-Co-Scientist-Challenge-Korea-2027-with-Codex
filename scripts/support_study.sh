#!/usr/bin/env bash
# Compare frozen candidates with a single additional phase-fraction assumption.
set -euo pipefail
bank=$1
part=$2
jobs=${3:-1}
case "$part" in
    tune|test) ;;
    *) exit 2 ;;
esac
folder="support-$bank-$part"
case "$bank" in
    simplex|faint)
        prev="$bank/$part-run/f"
        sha256sum --quiet --check "$bank/$part-run/frozen.sha256";;
    split) prev="fit-$part-nominal-base" ;;
    separate) prev="fit-$part-nominal" ;;
    *) exit 2 ;;
esac
sha256sum --quiet --check "balance-$bank-$part/frozen.sha256"
input="$bank/$part"
mkdir "$folder"
if [[ "$bank" == simplex ]]; then
    features="$folder/features.jsonl"
    python -W ignore -m pxrd.refit.choice "$input" "$prev.jsonl" "$prev-pred.jsonl" \
        frequency.json "$features" --workers "$jobs" --compare "balance-$bank-$part/choices.jsonl"
else
    features="choice/$bank-$part.jsonl"
    sha256sum --quiet --check "choice/$part.sha256"
fi
python -W ignore -m pxrd.refit.support "$input" "$prev.jsonl" "$features" \
    "$folder/choices.jsonl" --workers "$jobs"
sha256sum "$folder/choices.jsonl" "$prev.jsonl" "$features" > "$folder/frozen.sha256"
sha256sum --quiet --check "$folder/frozen.sha256"
arms=()
for key in balanced f support jacobian amount; do arms+=(--arm "$key" "$folder/choices.jsonl" "$key"); done
python -W ignore -m pxrd.refit.paired "$input.json" "$prev.jsonl" \
    "${arms[@]}" --workers "$jobs" > "$folder/paired.json"
