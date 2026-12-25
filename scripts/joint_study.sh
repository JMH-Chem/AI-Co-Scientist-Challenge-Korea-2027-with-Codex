#!/usr/bin/env bash
# Run inside precision for synthetic studies; inside ndb or jdb for prediction.
set -euo pipefail
part=${1:?tune, test, predict}
bank=${2:?full, miss, cross or n, j}
jobs=${3:-1}
task=${4:-joint}
flags=()
extra=()
case "$task" in
    joint|reindex|variants|residual|marginal|mono|ablation|root|fisher) ;;
    ortho) flags=(--ortho) ;;
    *) exit 2 ;;
esac
case "$part" in
    tune|test)
        key="$part-$bank"
        inputs="split/$part"
        fit="$part-metric-$bank.jsonl"
        lib=.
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
        fit="rm-$key.jsonl"
        lib=../precision ;;
    *) exit 2 ;;
esac
control="window-$key"
if [[ "$task" == reindex ]]; then
    control="reconsider-$key"
    flags=(--reindex "$lib/alex.json")
    extra=("$lib/alex.json" "$control/frozen.sha256")
    if [[ "$part" == predict ]]; then
        for stage in protected reconsider; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
    fi
elif [[ "$task" == mono || "$task" == ablation || "$task" == root || "$task" == fisher ]]; then
    control="variants-$key"
    flags=("--$task")
    extra=("$control/frozen.sha256")
    if [[ "$task" == root || "$task" == fisher ]]; then
        flags+=( "$lib/alex.json" "$lib/variants.json" )
        extra+=( "$lib/alex.json" "$lib/variants.json" )
        printf '%s  %s\n' 2cebcac0f298e13b8a5a12183eebb50dea6d8f4a8487c30ad0ba5fe1b143c081 "$lib/alex.json" \
            55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3 "$lib/variants.json" \
            | sha256sum --quiet --check -
    fi
    if [[ "$part" == predict ]]; then
        for stage in protected reconsider reindex variants; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
    fi
elif [[ "$task" == variants || "$task" == residual || "$task" == marginal ]]; then
    control="reindex-$key"
    flags=(--variants)
    extra=("$control/frozen.sha256")
    if [[ "$task" == residual || "$task" == marginal ]]; then
        flags=("--$task" "$lib/alex.json")
        extra+=("$lib/alex.json")
    fi
    if [[ "$part" == predict ]]; then
        for stage in protected reconsider reindex; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
    fi
fi
primary="$control/final.jsonl"
sha256sum --check --quiet "$control/frozen.sha256"
for file in "$fit" "$primary"; do
    grep -Fqx "$(sha256sum "$file")" "$control/frozen.sha256"
done
donors="$lib/axis-templates.json"
expected=0c6f75ca0b6adbb6e6541dc98bf4361ceb78e5dbd7793ce954d1b2b7c87bc130
if [[ "$task" == ortho ]]; then
    donors="$lib/alex.json"
    expected=2cebcac0f298e13b8a5a12183eebb50dea6d8f4a8487c30ad0ba5fe1b143c081
elif [[ "$task" == mono ]]; then
    donors="$lib/mono.json"
    expected=$(python -c 'from pxrd.prototypes.mono_sources import DIGEST; print(DIGEST)')
elif [[ "$task" == variants || "$task" == ablation ]]; then
    donors="$lib/variants.json"
    expected=55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3
fi
printf '%s  %s\n' "$expected" "$donors" | sha256sum --quiet --check -
out="$task-$key"
mkdir "$out"
sha256sum "$fit" "$primary" "$inputs"/{samples.json,profiles.npz} "$donors" \
    "$lib"/{anrl,ordered}.json "${extra[@]}" >"$out/frozen.sha256"
python -W ignore -m pxrd.prototypes.joint "$inputs" "$fit" "$primary" "$donors" \
    "$out/final.jsonl" --workers "$jobs" "${flags[@]}"
sha256sum "$out/final.jsonl" >>"$out/frozen.sha256"
sha256sum --check --quiet "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    tag="${bank}${task}"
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
fi
