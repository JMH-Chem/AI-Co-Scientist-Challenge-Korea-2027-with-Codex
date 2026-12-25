#!/usr/bin/env bash
# Element replacement from the base catalogue. Only previously
# unaccepted observations are eligible for another proposal.
set -euo pipefail
part=${1:?tune or test}
bank=${2:?full, miss or cross}
jobs=${3:-1}
family=${4:-substitution}
proposal=${5:-search}
case "$family" in
    substitution) stem=substitute; prior="sites-$part-$bank.jsonl";;
    exchange|anchor|partners|co_phases|orbit|vacancy|anrl|ordered) stem="$family"; prior="substitute-$part-$bank/final.jsonl";;
    *) exit 2;;
esac
case "$part" in
    tune|test) ;;
    *) exit 2;;
esac
case "$bank" in
    full) shift_kind=none ;;
    miss) shift_kind=single ;;
    cross) shift_kind=source ;;
    *) exit 2;;
esac
name="$part-$bank"
base="$prior"
folder="$stem-$name"
scan="split/$part"
fit="$part-metric-$bank.jsonl"
pick="m-$part/$bank.jsonl"
if [[ "$bank" == cross ]]; then
    scan="../afdb/cross/$part"
    fit="cross-$part-scale.jsonl"
    pick="cross-$part-q.jsonl"
fi
test -s "$base" || exit 2
donors=donor-mask.bin
expected=2cd16b543e0bdc9778b5a1aad92c5b22a6c098cb11db9b67bc67d94893003718
if [[ "$family" == anrl ]]; then
    donors=anrl.json
    expected=57111dd924f608fe0498efadf4bf7fa1b87301d66ddf64bc6dff2953c7254015
elif [[ "$family" == ordered ]]; then
    donors=ordered.json
    expected=ebe205539e7ef27860d20ef75af3ed7a163662d3698958918f83412078297e32
fi
printf '%s  %s\n' "$expected" "$donors" | sha256sum --quiet --check -
if [[ "$family" != substitution ]]; then
    sha256sum --quiet --check "substitute-$name/frozen.sha256"
fi
case "$proposal" in
    search) ;;
    pool)
        # Only the independently generated, input-only SUB branches are
        # interchangeable. Never reuse a sequential or pooled decision.
        case "$bank/$family" in
            cross/exchange|cross/anchor|cross/partners|cross/co_phases) ;;
            *) exit 2 ;;
        esac
        cache="pool-raw-$name/$family"
        sha256sum --check --quiet "$cache.sha256"
        sha256sum "$fit" "$pick" "$base" "$donors" "$cache.jsonl" | cmp - "$cache.sha256" ;;
    *) exit 2 ;;
esac
mkdir "$folder"
if [[ "$proposal" == pool ]]; then
    cp "$cache.jsonl" "$folder/raw.jsonl"
    cmp "$cache.jsonl" "$folder/raw.jsonl"
else
    python -W ignore -m pxrd.prototypes.complete "$scan" "$fit" "$pick" "$folder/raw.jsonl" \
        --donors "$donors" --family "$family" --preserve "$base" --workers "$jobs"
fi
python -W ignore -m pxrd.prototypes.confirm "$scan" "$fit" "$folder/raw.jsonl" \
    "$folder/confirmed.jsonl" --primary "$base"
python -W ignore -m pxrd.prototypes.relax "$scan" "$fit" "$folder/confirmed.jsonl" \
    "$folder/final.jsonl" "$folder/raw.jsonl" --workers "$jobs"
sha256sum "$fit" "$pick" "$base" "$donors" "$folder/"*.jsonl > "$folder/frozen.sha256"
sha256sum --quiet --check "$folder/frozen.sha256"
# Only evaluation of the omitted source needs a database containing it.
proposals="$PWD/$folder/final.jsonl"
manifest=$(realpath "$scan.json")
proof=()
if [[ "$family" == co_phases ]]; then proof=(--evidence "$(realpath "$fit")"); fi
(
    if [[ "$bank" == cross ]]; then
        cd ../afdb
    fi
    python -W ignore -m pxrd.prototypes.check "$manifest" "$proposals" \
        --shift "$shift_kind" --workers "$jobs" "${proof[@]}"
) > "$folder/summary.json"
