#!/usr/bin/env bash
# Test a disjoint public prototype dictionary and a WINDOW-preserving extension.
# Synthetic truth is read only in paired, after both decision files are sealed.
set -euo pipefail
part=${1:?tune, test or predict}
bank=${2:?full, miss, cross, n or j}
jobs=${3:-1}
action=${4:-window}
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || exit 2
case "$part/$bank/$action" in
    tune/*/window|test/*/window|tune/cross/prepare|test/cross/prepare)
        key="$part-$bank"
        motifs=diverse150.json
        inputs="split/$part"
        fit="$part-metric-$bank.jsonl"
        pick="m-$part/$bank.jsonl"
        case "$bank" in
            full) shift_kind=none ;;
            miss) shift_kind=single ;;
            cross)
                inputs="../afdb/cross/$part"
                fit="cross-$part-scale.jsonl"
                pick="cross-$part-q.jsonl"
                shift_kind=source ;;
            *) exit 2 ;;
        esac ;;
    predict/[nj]/strict|predict/[nj]/window)
        key="$bank"
        motifs=../precision/diverse150.json
        inputs=pxrd-challenge/inputs
        fit="rm-$key.jsonl"
        pick="rm-$key-final.jsonl"
        for stage in rm fb fcav fbv; do
            sha256sum --quiet --check "runs/$key$stage.sha256"
        done ;;
    *) exit 2 ;;
esac
expected=fe38afe6696f9645ddad6e5f38ebff66cfdbca0915e51c9dae94a0348e21b3a7
printf '%s  %s\n' "$expected" "$motifs" | sha256sum --quiet --check -
base="sites-$key.jsonl"
cache="diverse-sites-$key"
raw="$cache/raw.jsonl"
if [[ "$action" == prepare || "$action" == strict ]]; then
    mkdir "$cache"
    sha256sum "$fit" "$pick" "$base" "$motifs" > "$cache/frozen.sha256"
    python -W ignore -m pxrd.prototypes.complete "$inputs" "$fit" "$pick" "$raw" \
        --donors "$motifs" --family public --preserve "$base" --workers "$jobs"
    sha256sum "$raw" >> "$cache/frozen.sha256"
    sha256sum --quiet --check "$cache/frozen.sha256"
    if [[ "$action" == prepare ]]; then exit 0; fi
    python -W ignore -m pxrd.prototypes.confirm "$inputs" "$fit" "$raw" \
        "$cache/confirmed.jsonl" --primary "$base"
    python -W ignore -m pxrd.prototypes.relax "$inputs" "$fit" "$cache/confirmed.jsonl" \
        "$cache/final.jsonl" "$raw" --workers "$jobs"
    sha256sum "$cache/confirmed.jsonl" "$cache/final.jsonl" >> "$cache/frozen.sha256"
    sha256sum --quiet --check "$cache/frozen.sha256"
    python -W ignore -m pxrd.prototypes.freeze "$cache/final.jsonl" --tag "${key}diverse" \
        --fallback "f-$key.jsonl" "balance-$key.jsonl" --method balanced
    sha256sum --quiet --check "runs/${key}diverse.sha256"
    sha256sum "runs/${key}diverse.sha256"
    exit 0
fi
control="window-$key"
if [[ "$part" == predict ]]; then
    for stage in diverse window; do
        sha256sum --quiet --check "runs/$key$stage.sha256"
    done
fi
for d in "$cache" "$control"; do sha256sum --quiet --check "$d/frozen.sha256"; done
for file in "$fit" "$pick" "$base" "$motifs" "$raw"; do
    grep -Fqx "$(sha256sum "$file")" "$cache/frozen.sha256"
done
for file in "$fit" "$control/final.jsonl"; do
    grep -Fqx "$(sha256sum "$file")" "$control/frozen.sha256"
done
out="diverse-window-$key"
mkdir "$out"
sha256sum "$fit" "$control/final.jsonl" "$raw" > "$out/frozen.sha256"
python -W ignore -m pxrd.prototypes.window "$inputs" "$fit" "$control/final.jsonl" \
    "$out/final.jsonl" "$raw" --protect-window
sha256sum "$out/final.jsonl" >> "$out/frozen.sha256"
sha256sum --quiet --check "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    python -W ignore -m pxrd.prototypes.freeze "$out/final.jsonl" --tag "${key}diversewindow" \
        --fraction 0.60 --fallback "f-$key.jsonl" "balance-$key.jsonl" --method balanced
    sha256sum --quiet --check "runs/${key}diversewindow.sha256"
    sha256sum "runs/${key}diversewindow.sha256"
else
    manifest=$(realpath "$inputs.json")
    previous=$(realpath "$control/final.jsonl")
    decisions=$(realpath "$out/final.jsonl")
    evidence=$(realpath "$fit")
    (
        if [[ "$bank" == cross ]]; then cd ../afdb; fi
        python -W ignore -m pxrd.prototypes.paired "$manifest" "$previous" "$decisions" "$evidence" \
            --shift "$shift_kind" --workers "$jobs"
    ) > "$out/summary.json"
fi
