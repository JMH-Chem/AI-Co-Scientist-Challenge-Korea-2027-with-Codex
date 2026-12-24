#!/usr/bin/env bash
# Compare the same rankers on explicitly named synthetic observations.
set -euo pipefail
source_bank=${1:?faint, simplex, cohort, separate or split}
part=${2:?tune or test}
jobs=${3:-1}
case "$part" in
    tune|test) ;;
    *) exit 2;;
esac
case "$source_bank" in
    faint|simplex|cohort)
        prev="$source_bank/$part-run/f"
        sha256sum --check --quiet "$source_bank/$part-run/frozen.sha256";;
    separate) prev="fit-$part-nominal";;
    split) prev="fit-$part-nominal-base";;
    *) exit 2;;
esac
path="$source_bank/$part"
folder="balance-$source_bank-$part"
mkdir "$folder"
python -W ignore -m pxrd.refit.balance "$path" "$prev.jsonl" "$prev-pred.jsonl" \
    frequency.json "$folder/choices.jsonl" --workers "$jobs"
sha256sum "$folder/choices.jsonl" "$prev.jsonl" "$prev-pred.jsonl" frequency.json > "$folder/frozen.sha256"
sha256sum --check --quiet "$folder/frozen.sha256"
arms=()
for arm in f {wls,blend}_{raw,mild,full}{,_pool}; do
    arms+=(--arm "$arm" "$folder/choices.jsonl" "$arm")
done
python -W ignore -m pxrd.refit.paired "$path.json" "$prev.jsonl" \
    "${arms[@]}" --workers "$jobs" > "$folder/paired.json"
