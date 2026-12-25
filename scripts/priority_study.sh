#!/usr/bin/env bash
# Use only the frozen WINDOW and its two independent extensions.
set -euo pipefail
part=${1:?tune, test or predict}
bank=${2:?full, miss, cross, n or j}
jobs=${3:-1}
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || exit 2
case "$part" in
    tune|test)
        key="$part-$bank"
        inputs="split/$part"
        fit="$part-metric-$bank.jsonl"
        case "$bank" in
            full) shift_kind=none ;;
            miss) shift_kind=single ;;
            cross)
                shift_kind=source
                inputs="../afdb/cross/$part"
                fit="cross-$part-scale.jsonl" ;;
            *) exit 2 ;;
        esac ;;
    predict)
        case "$bank" in n|j) ;; *) exit 2 ;; esac
        key="$bank"
        fit="rm-$key.jsonl"
        for name in rm fb window protected diversewindow; do
            sha256sum --quiet --check "runs/$key$name.sha256"
        done ;;
    *) exit 2 ;;
esac
out="priority-$key"
sources=()
for branch in window protected diverse-window; do
    d="$branch-$key"
    sha256sum --quiet --check "$d/frozen.sha256"
    for path in "$fit" "$d/final.jsonl"; do
        grep -Fqx "$(sha256sum "$path")" "$d/frozen.sha256"
    done
    if [[ "$branch" != window ]]; then
        grep -Fqx "$(sha256sum "window-$key/final.jsonl")" "$d/frozen.sha256"
    fi
    sources+=("$d/final.jsonl")
done
mkdir "$out"
sha256sum "$fit" "${sources[@]}" > "$out/frozen.sha256"
python -W ignore -m pxrd.prototypes.priority "$fit" "${sources[@]}" "$out/final.jsonl" > "$out/totals.json"
sha256sum "$out/final.jsonl" "$out/totals.json" >> "$out/frozen.sha256"
sha256sum --quiet --check "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    python -W ignore -m pxrd.prototypes.freeze "$out/final.jsonl" --tag "${key}priority" \
        --evidence "$fit" --fraction 0.60 --fallback "f-$key.jsonl" "balance-$key.jsonl" --method balanced
    sha256sum --quiet --check "runs/${key}priority.sha256"
    sha256sum "runs/${key}priority.sha256"
else
    manifest=$(realpath "$inputs.json")
    previous=$(realpath "protected-$key/final.jsonl")
    combined=$(realpath "$out/final.jsonl")
    evidence=$(realpath "$fit")
    (
        if [[ "$bank" == cross ]]; then cd ../afdb; fi
        python -W ignore -m pxrd.prototypes.paired "$manifest" "$previous" "$combined" "$evidence" \
            --shift "$shift_kind" --workers "$jobs"
    ) > "$out/summary.json"
fi
