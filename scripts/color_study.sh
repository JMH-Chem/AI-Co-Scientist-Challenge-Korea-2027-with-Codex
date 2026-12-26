#!/usr/bin/env bash
# Run inside precision for synthetic studies; inside ndb or jdb for prediction.
set -euo pipefail
part=${1:?tune, test, predict}
bank=${2:?full, miss, cross or n, j}
jobs=${3:-1}
task=${4:-color}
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
        for stage in rm fb fcav fbv substitution window; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
        key="$bank"
        inputs=pxrd-challenge/inputs
        fit="rm-$key.jsonl" ;;
    *) exit 2 ;;
esac
control="window-$key"
flags=()
extra=()
case "$task" in
    color) ;;
    edit)
        control="reconsider-$key"
        flags=(--edit)
        extra=("$control/frozen.sha256")
        if [[ "$part" == predict ]]; then
            for stage in protected reconsider; do
                sha256sum --quiet --check "runs/$bank$stage.sha256"
            done
        fi ;;
    contact)
        control="bands-$key"
        table=./contacts.json
        if [[ "$part" == predict ]]; then
            table=../precision/contacts.json
            for stage in protected reconsider reindex variants bands; do
                sha256sum --quiet --check "runs/$bank$stage.sha256"
            done
        fi
        pin=$(python -c 'from pxrd.prototypes.contact_stats import DIGEST; print(DIGEST)')
        printf '%s  %s\n' "$pin" "$table" | sha256sum --quiet --check -
        extra=("$control/frozen.sha256" "$table") ;;
    fourier|geometry|coupled)
        if [[ "$task" == geometry ]]; then
            [[ "$part" == tune ]] || exit 2
            flags=(--edit)
        elif [[ "$task" == coupled ]]; then
            flags=(--coupled)
        else
            flags=(--fourier)
        fi
        control="variants-$key"
        extra=("$control/frozen.sha256")
        if [[ "$part" == predict ]]; then
            for stage in protected reconsider reindex variants; do
                sha256sum --quiet --check "runs/$bank$stage.sha256"
            done
        fi ;;
    *) exit 2 ;;
esac
primary="$control/final.jsonl"
sha256sum --check --quiet "$control/frozen.sha256"
for file in "$fit" "$primary"; do
    grep -Fqx "$(sha256sum "$file")" "$control/frozen.sha256"
done
out="$task-$key"
mkdir "$out"
sha256sum "$fit" "$primary" "$inputs"/{samples.json,profiles.npz} "${extra[@]}" >"$out/frozen.sha256"
if [[ "$task" == contact ]]; then
    python -W ignore -m pxrd.prototypes.contact "$inputs" "$fit" "$primary" "$table" \
        "$out/control.jsonl" "$out/final.jsonl" "$pin"
    sha256sum "$out/control.jsonl" >>"$out/frozen.sha256"
else
    python -W ignore -m pxrd.prototypes.color "$inputs" "$fit" "$primary" "$out/final.jsonl" "${flags[@]}"
fi
sha256sum "$out/final.jsonl" >>"$out/frozen.sha256"
sha256sum --check --quiet "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    tag="${bank}$task"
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
    if [[ "$task" == contact ]]; then
        unfiltered=$(realpath "$out/control.jsonl")
        (
            if [[ "$bank" == cross ]]; then cd ../afdb; fi
            python -W ignore -m pxrd.prototypes.paired "$manifest" "$previous" "$unfiltered" "$evidence" \
                --shift "$shift_kind" --workers "$jobs"
        ) >"$out/control.json"
        (
            if [[ "$bank" == cross ]]; then cd ../afdb; fi
            python -W ignore -m pxrd.prototypes.paired "$manifest" "$unfiltered" "$proposal" "$evidence" \
                --shift "$shift_kind" --workers "$jobs"
        ) >"$out/increment.json"
    fi
fi
