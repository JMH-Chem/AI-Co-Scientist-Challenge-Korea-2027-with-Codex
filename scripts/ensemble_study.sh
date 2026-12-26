#!/usr/bin/env bash
# Require exactly the qualified public replacements in their registered order.
set -euo pipefail
[[ $# == 4 && $4 == ensemble && $3 =~ ^[1-9][0-9]*$ ]] || exit 2
part=$1
bank=$2
jobs=$3
repo=$(cd "$(dirname "$0")/.." && pwd -P)
case "$part" in
    tune|test)
        key="$part-$bank"
        inputs="split/$part"
        fit="$part-metric-$bank.jsonl"
        case "$bank" in
            full) shift_kind=none ;;
            miss) shift_kind=single ;;
            cross)
                inputs="../afdb/cross/$part"
                fit="cross-$part-scale.jsonl"
                shift_kind=source ;;
            *) exit 2 ;;
        esac ;;
    predict)
        case "$bank" in n|j) ;; *) exit 2 ;; esac
        key="$bank"
        inputs=pxrd-challenge/inputs
        fit="rm-$key.jsonl"
        for step in rm fb fcav fbv substitution window protected reconsider reindex variants bands replace tilt; do
            sha256sum --check --quiet "runs/$bank$step.sha256"
        done ;;
    *) exit 2 ;;
esac
out="ensemble-$key"
primary="bands-$key/final.jsonl"
prior="bands-$key/frozen.sha256"
arms=(replace tilt)
public=()
files=("$fit" "$primary" "$prior" "$inputs/samples.json" "$inputs/profiles.npz")
if [[ "$part" == predict ]]; then
    files+=("balance-$key.jsonl")
    public=(--public "balance-$key.jsonl")
fi
common=("${files[@]}")
for arm in "${arms[@]}"; do
    listing="$arm-$key/frozen.sha256"
    grep -Fqx "$(sha256sum "$listing")" "$repo/docs/ensemble-inputs.sha256"
    sha256sum --check --quiet "$listing"
    for item in "${common[@]}" "$arm-$key/final.jsonl"; do
        grep -Fqx "$(sha256sum "$item")" "$listing"
    done
    files+=("$listing" "$arm-$key/final.jsonl")
done
sha256sum --check --quiet "$prior"
mkdir "$out"
sha256sum "${files[@]}" >"$out/frozen.sha256"
python -W ignore -m pxrd.prototypes.ensemble "$key" "$inputs/samples.json" "$fit" \
    "$out/final.jsonl" "${arms[@]}" "${public[@]}"
sha256sum "$out/final.jsonl" >>"$out/frozen.sha256"
sha256sum --check --quiet "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    tag="${bank}ensemble"
    python -W ignore -m pxrd.prototypes.freeze "$out/final.jsonl" --tag "$tag" --evidence "$fit" \
        --fallback "f-$bank.jsonl" "balance-$bank.jsonl" --method balanced --fraction 0.60
    sha256sum --check --quiet "runs/$tag.sha256"
    sha256sum "runs/$tag.sha256"
else
    manifest=$(realpath "$inputs.json")
    previous=$(realpath "$primary")
    proposal=$(realpath "$out/final.jsonl")
    evidence=$(realpath "$fit")
    (
        if [[ "$bank" == cross ]]; then cd ../afdb; fi
        python -W ignore -m pxrd.prototypes.paired "$manifest" "$previous" "$proposal" "$evidence" \
            --shift "$shift_kind" --workers "$jobs"
    ) >"$out/summary.json"
    for arm in "${arms[@]}"; do
        previous=$(realpath "$arm-$key/final.jsonl")
        (
            if [[ "$bank" == cross ]]; then cd ../afdb; fi
            python -W ignore -m pxrd.prototypes.paired "$manifest" "$previous" "$proposal" "$evidence" \
                --shift "$shift_kind" --workers "$jobs"
        ) >"$out/$arm.json"
    done
fi
