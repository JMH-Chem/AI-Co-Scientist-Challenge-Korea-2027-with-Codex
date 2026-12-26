#!/usr/bin/env bash
# Combine only independently frozen decisions in their registered order.
set -euo pipefail
[[ $# == 4 && $3 =~ ^[1-9][0-9]*$ ]] || exit 2
method=$4
options=()
case "$method" in
    ensemble) arms=(replace tilt) ;;
    branches) arms=(fine ensemble); options=(--branches) ;;
    routed) arms=(branches symprec); options=(--routed) ;;
    *) exit 2 ;;
esac
part=$1
bank=$2
jobs=$3
repo=$(cd "$(dirname "$0")/.." && pwd -P)
pins="$repo/docs/$method-inputs.sha256"
if [[ "$part" == forward ]]; then
    # Fresh observations have their own input and parent seals. Keep the
    # replay, study and registered panel paths pinned to their published lists.
    [[ "$bank" == j && "$(realpath -e pxrd-challenge/inputs)" == "$(realpath -e ../inputs)" ]] || exit 2
    (cd .. && sha256sum --check --quiet forward.sha256)
    pins="../forward-$method.sha256"
    part=predict
fi
if [[ "$part" == replay ]]; then
    # Replayed N manifests point to three earlier inputs under their standalone names.
    if [[ "$bank" == n ]]; then pins="$repo/docs/$method-replay-n.sha256"; fi
    part=predict
fi
if [[ "$part" == counting || "$part" == regimes ]]; then
    [[ "$part" == regimes || "$method" != routed ]] || exit 2
    [[ "$bank" == j && "$(realpath -e pxrd-challenge/inputs)" == "$(realpath -e ../inputs)" ]] || exit 2
    # Each fresh synthetic panel has separate pins and anonymous IDs.
    pins="$repo/docs/$part-$method-inputs.sha256"
    python - "$part" <<'PY'
import json
import sys
from pathlib import Path
from pxrd.refit import counting_draw, regimes_draw
panel = sys.argv[1]
source, n = ((counting_draw, 2 * counting_draw.SIZE) if panel == "counting"
             else (regimes_draw, regimes_draw.SIZE))
ids = [s["sample_id"] for s in json.loads(Path("pxrd-challenge/inputs/samples.json").read_bytes())]
if ids != [source.sid(i) for i in range(n)]:
    raise ValueError(f"unexpected {panel} panel")
PY
    part=predict
fi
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
        for step in rm fb fcav fbv substitution window protected reconsider reindex variants bands "${arms[@]}"; do
            sha256sum --check --quiet "runs/$bank$step.sha256"
        done ;;
    *) exit 2 ;;
esac
out="$method-$key"
primary="bands-$key/final.jsonl"
prior="bands-$key/frozen.sha256"
public=()
files=("$fit" "$primary" "$prior" "$inputs/samples.json" "$inputs/profiles.npz")
if [[ "$part" == predict ]]; then
    files+=("balance-$key.jsonl")
    public=(--public "balance-$key.jsonl")
fi
common=("${files[@]}")
for arm in "${arms[@]}"; do
    listing="$arm-$key/frozen.sha256"
    grep -Fqx "$(sha256sum "$listing")" "$pins"
    sha256sum --check --quiet "$listing"
    for item in "${common[@]}" "$arm-$key/final.jsonl"; do
        # FINE and SYMPREC cannot change a public fit. Their submission
        # manifests verify the FB fallback, which never enters their search.
        if [[ "$arm" =~ ^(fine|symprec)$ && "$item" == "balance-$key.jsonl" ]]; then
            grep -Fqx "$(sha256sum "$item")" "runs/$bank$arm.sha256"
        else
            grep -Fqx "$(sha256sum "$item")" "$listing"
        fi
    done
    files+=("$listing" "$arm-$key/final.jsonl")
done
sha256sum --check --quiet "$prior"
mkdir "$out"
sha256sum "${files[@]}" >"$out/frozen.sha256"
python -W ignore -m pxrd.prototypes.ensemble "$key" "$inputs/samples.json" "$fit" \
    "$out/final.jsonl" "${arms[@]}" "${public[@]}" "${options[@]}"
sha256sum "$out/final.jsonl" >>"$out/frozen.sha256"
sha256sum --check --quiet "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    tag="${bank}${method}"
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
    if [[ "$method" == branches || "$method" == routed ]]; then
        python -m "pxrd.prototypes.$method" "$out"
    fi
fi
