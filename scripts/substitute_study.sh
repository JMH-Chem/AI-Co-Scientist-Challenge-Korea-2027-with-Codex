#!/usr/bin/env bash
# Element replacement from the base catalogue. Only previously
# unaccepted observations are eligible for another proposal.
set -euo pipefail
part=${1:?tune or test}
bank=${2:?full or miss}
jobs=${3:-1}
family=${4:-substitution}
case "$family" in
    substitution) stem=substitute; prior="sites-$part-$bank.jsonl";;
    exchange) stem=exchange; prior="substitute-$part-$bank/final.jsonl";;
    *) exit 2;;
esac
case "$part" in
    tune|test) ;;
    *) exit 2;;
esac
case "$bank" in
    full) shift_kind=none ;;
    miss) shift_kind=single ;;
    *) exit 2;;
esac
name="$part-$bank"
base="$prior"
folder="$stem-$name"
scan="split/$part"
fit="$part-metric-$bank.jsonl"
pick="m-$part/$bank.jsonl"
test -s "$base" && test -s donor-mask.bin || exit 2
printf '%s  %s\n' 2cd16b543e0bdc9778b5a1aad92c5b22a6c098cb11db9b67bc67d94893003718 donor-mask.bin |
    sha256sum --quiet --check -
if [[ "$family" == exchange ]]; then
    sha256sum --quiet --check "substitute-$name/frozen.sha256"
fi
mkdir "$folder"
python -W ignore -m pxrd.prototypes.complete "$scan" "$fit" "$pick" "$folder/raw.jsonl" \
    --donors donor-mask.bin --family "$family" --preserve "$base" --workers "$jobs"
python -W ignore -m pxrd.prototypes.confirm "$scan" "$fit" "$folder/raw.jsonl" \
    "$folder/confirmed.jsonl" --primary "$base"
python -W ignore -m pxrd.prototypes.relax "$scan" "$fit" "$folder/confirmed.jsonl" \
    "$folder/final.jsonl" "$folder/raw.jsonl" --workers "$jobs"
sha256sum "$fit" "$pick" "$base" donor-mask.bin "$folder/"*.jsonl > "$folder/frozen.sha256"
sha256sum --quiet --check "$folder/frozen.sha256"
python -W ignore -m pxrd.prototypes.check "$scan.json" "$folder/final.jsonl" \
    --shift "$shift_kind" --workers "$jobs" > "$folder/summary.json"
