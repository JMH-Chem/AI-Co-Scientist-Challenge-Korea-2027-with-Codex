#!/usr/bin/env bash
# The synthetic measurements are selected explicitly. No challenge paths.
set -euo pipefail
source_bank=${1:?faint, separate or split}
part=${2:?tune or test}
jobs=${3:-1}
case "$part" in
    tune|test) ;;
    *) exit 2;;
esac
case "$source_bank" in
    faint) prev="faint/$part-run/f"; sha256sum --check --quiet "faint/$part-run/frozen.sha256";;
    separate) prev="fit-$part-nominal";;
    split) prev="fit-$part-nominal-base";;
    *) exit 2;;
esac
path="$source_bank/$part"
folder="pairs-$source_bank-$part"
mkdir "$folder"
python -m pxrd.refit.pairs "$path" "$prev.jsonl" "$prev-pred.jsonl" \
    "$folder/search.jsonl" "$folder/choices.jsonl" --workers "$jobs"
sha256sum "$folder/"*.jsonl > "$folder/frozen.sha256"
sha256sum --check --quiet "$folder/frozen.sha256"
arms=()
for arm in f joint_wls joint_likelihood joint_huber joint_constrained joint_predictive; do
    arms+=(--arm "$arm" "$folder/choices.jsonl" "$arm")
done
python -W ignore -m pxrd.refit.paired "$path.json" "$folder/search.jsonl" \
    "${arms[@]}" --workers "$jobs" > "$folder/paired.json"
python -W ignore -m pxrd.refit.evaluate "$folder/search.jsonl" "$path.json" \
    --predictions "$folder/choices.jsonl" --workers "$jobs" > "$folder/summary.json"
