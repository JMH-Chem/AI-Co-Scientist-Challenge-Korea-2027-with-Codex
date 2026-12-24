#!/usr/bin/env bash
# Run after the corresponding frozen SUB records. Only synthetic runs read truth.
set -euo pipefail
part=${1:?tune, test or predict}
bank=${2:?full, miss, af, n, extended or j}
jobs=${3:-1}
case "$part" in
    tune|test)
        case "$bank" in
            full) shift_kind=none ;;
            miss) shift_kind=single ;;
            *) exit 2 ;;
        esac
        key="$part-$bank"
        inputs="split/$part"
        fit="$part-metric-$bank.jsonl"
        sub="substitute-$key"
        ;;
    predict)
        case "$bank" in af|n|extended|j) ;; *) exit 2 ;; esac
        for stage in rm fb fcav fbv substitution; do
            sha256sum --quiet --check "runs/$bank$stage.sha256"
        done
        key="$bank"
        inputs=pxrd-challenge/inputs
        fit="rm-$key.jsonl"
        sub="substitution-$key"
        ;;
    *) exit 2 ;;
esac
out="window-$key"
sha256sum --quiet --check "$sub/frozen.sha256"
mkdir "$out"
branches=("cubic-$key.jsonl" "axial-$key.jsonl" "public-$key.jsonl" "$sub/raw.jsonl")
sha256sum "$fit" "$sub/final.jsonl" "${branches[@]}" > "$out/frozen.sha256"
python -W ignore -m pxrd.prototypes.window "$inputs" "$fit" "$sub/final.jsonl" \
    "$out/final.jsonl" "${branches[@]}"
sha256sum "$out/final.jsonl" >> "$out/frozen.sha256"
sha256sum --check --quiet "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    tag="${bank}window"
    python -W ignore -m pxrd.prototypes.freeze "$out/final.jsonl" --tag "$tag" \
        --fallback "f-$bank.jsonl" "balance-$bank.jsonl" --method balanced --fraction 0.60
    sha256sum --check --quiet "runs/$tag.sha256"
    sha256sum "runs/$tag.sha256"
else
    python -W ignore -m pxrd.prototypes.check "$inputs.json" "$out/final.jsonl" \
        --shift "$shift_kind" --workers "$jobs" >"$out/summary.json"
fi
