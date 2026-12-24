#!/usr/bin/env bash
# Add proposals from a disjoint non-AFLOW donor sample. Only previously
# unaccepted observations are eligible for another proposal.
set -euo pipefail
part=${1:?tune or test}
bank=${2:?full or miss}
prior=${3:?sites, trust or both}
jobs=${4:-1}
case "$part" in
    tune|test) ;;
    *) exit 2;;
esac
case "$prior" in
    sites|trust|both) ;;
    *) exit 2;;
esac
case "$bank" in
    full) shift_kind=none ;;
    miss) shift_kind=single ;;
    *) exit 2;;
esac
name="$part-$bank"
base="$prior-$name.jsonl"
folder="diverse-$prior-$name"
scan="split/$part"
fit="$part-metric-$bank.jsonl"
pick="m-$part/$bank.jsonl"
test -s "$base" && test -s diverse150.json || exit 2
mkdir "$folder"
python -W ignore -m pxrd.prototypes.complete "$scan" "$fit" "$pick" "$folder/raw.jsonl" \
    --donors diverse150.json --family public --preserve "$base" --workers "$jobs"
python -W ignore -m pxrd.prototypes.confirm "$scan" "$fit" "$folder/raw.jsonl" \
    "$folder/confirmed.jsonl" --primary "$base"
python -W ignore -m pxrd.prototypes.relax "$scan" "$fit" "$folder/confirmed.jsonl" \
    "$folder/final.jsonl" "$folder/raw.jsonl" --workers "$jobs"
sha256sum "$fit" "$pick" "$base" diverse150.json "$folder/"*.jsonl > "$folder/frozen.sha256"
sha256sum --quiet --check "$folder/frozen.sha256"
python -W ignore -m pxrd.prototypes.check "$scan.json" "$folder/final.jsonl" \
    --shift "$shift_kind" --workers "$jobs" > "$folder/summary.json"
