#!/usr/bin/env bash
# Run after the corresponding frozen SUB records. Only synthetic runs read truth.
set -euo pipefail
part=${1:?tune, test or predict}
bank=${2:?full, miss, cross, af, n, extended, j, k, l or x}
jobs=${3:-1}
stage_name=${4:-window}
extra=()
case "$stage_name" in
    window|vwindow) fraction=0.60 ;;
    spread) fraction=0.25;extra=(--spread) ;;
    *) exit 2 ;;
esac
case "$part" in
    tune|test)
        case "$bank" in
            full) shift_kind=none ;;
            miss) shift_kind=single ;;
            cross) shift_kind=source ;;
            *) exit 2 ;;
        esac
        key="$part-$bank"
        inputs="split/$part"
        fit="$part-metric-$bank.jsonl"
        sub="substitute-$key"
        if [[ "$bank" == cross ]]; then
            inputs="../afdb/cross/$part"
            fit="cross-$part-scale.jsonl"
        fi
        ;;
    predict)
        case "$bank" in af|n|extended|j|k|l|x) ;; *) exit 2 ;; esac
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
out="$stage_name-$key"
primary="$sub/final.jsonl"
if [[ "$stage_name" == spread ]]; then
    sha256sum --quiet --check "window-$key/frozen.sha256"
    primary="window-$key/final.jsonl"
    if [[ "$part" == predict ]]; then
        sha256sum --quiet --check "runs/${bank}window.sha256"
    fi
fi
sha256sum --quiet --check "$sub/frozen.sha256"
branches=("cubic-$key.jsonl" "axial-$key.jsonl" "public-$key.jsonl" "$sub/raw.jsonl")
controls=()
if [[ "$stage_name" == vwindow ]]; then
    case "$bank" in full|cross|n) ;; *) exit 2 ;; esac
    vaf="shards-viva_aflow-$key"
    sha256sum --check --quiet "$vaf/frozen.sha256"
    sha256sum --check --quiet "$vaf/sources.sha256"
    sha256sum --check --quiet "window-$key/frozen.sha256"
    if [[ "$part" == predict ]]; then
        sha256sum --check --quiet "runs/${bank}viva_aflow.sha256"
        sha256sum --check --quiet "runs/${bank}window.sha256"
    fi
    branches+=("$vaf/raw.jsonl")
    controls+=("window-$key/final.jsonl" "$vaf/final.jsonl")
fi
mkdir "$out"
sha256sum "$fit" "$primary" "${branches[@]}" "${controls[@]}" > "$out/frozen.sha256"
python -W ignore -m pxrd.prototypes.window "$inputs" "$fit" "$primary" \
    "$out/final.jsonl" "${branches[@]}" "${extra[@]}"
sha256sum "$out/final.jsonl" >> "$out/frozen.sha256"
sha256sum --check --quiet "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    tag="${bank}$stage_name"
    python -W ignore -m pxrd.prototypes.freeze "$out/final.jsonl" --tag "$tag" \
        --fallback "f-$bank.jsonl" "balance-$bank.jsonl" --method balanced --fraction "$fraction"
    sha256sum --check --quiet "runs/$tag.sha256"
    sha256sum "runs/$tag.sha256"
else
    manifest=$(realpath "$inputs.json")
    proposals="$PWD/$out/final.jsonl"
    if [[ "$stage_name" == vwindow ]]; then
        previous=$(realpath "window-$key/final.jsonl")
        evidence=$(realpath "$fit")
        (
            if [[ "$bank" == cross ]]; then cd ../afdb; fi
            python -W ignore -m pxrd.prototypes.paired "$manifest" "$previous" "$proposals" \
                "$evidence" --shift "$shift_kind" --workers "$jobs"
        ) > "$out/summary.json"
        exit
    fi
    (
        if [[ "$bank" == cross ]]; then cd ../afdb; fi
        python -W ignore -m pxrd.prototypes.check "$manifest" "$proposals" \
            --shift "$shift_kind" --workers "$jobs" "${extra[@]}"
    ) >"$out/summary.json"
fi
