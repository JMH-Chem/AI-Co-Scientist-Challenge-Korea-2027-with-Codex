#!/usr/bin/env bash
# Run inside precision for synthetic studies; inside ndb or jdb for prediction.
set -euo pipefail
part=${1:?tune, test, predict}
bank=${2:?full, miss, cross or n, j, x}
jobs=${3:-1}
case "$part" in
    tune|test)
        key="$part-$bank"
        inputs="split/$part"
        fit="$part-metric-$bank.jsonl"
        sub="substitute-$key"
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
        case "$bank" in n|j|x) ;; *) exit 2 ;; esac
        for stage in rm fb fcav fbv substitution window; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
        key="$bank"
        inputs=pxrd-challenge/inputs
        fit="rm-$key.jsonl"
        sub="substitution-$key" ;;
    *) exit 2 ;;
esac
control="window-$key"
primary="$control/final.jsonl"
sha256sum --check --quiet "$control/frozen.sha256"
for file in "$fit" "$primary"; do
    grep -Fqx "$(sha256sum "$file")" "$control/frozen.sha256"
done
protected="protected-$key"
sha256sum --check --quiet "$protected/frozen.sha256"
if [[ "$part" == predict ]]; then sha256sum --quiet --check "runs/${bank}protected.sha256"; fi
# The PROTECTED freeze lists the four original and seven supplementary
# branches in this order. Reuse only those exact, hash-verified proposals.
mapfile -t names < <(cut -c67- "$protected/frozen.sha256")
[[ ${#names[@]} == 16 && ${names[0]} == "$fit" && ${names[2]} == "$primary" &&
    ${names[3]} == "$primary" && ${names[15]} == "$protected/final.jsonl" ]] || exit 2
raw=("cubic-$key.jsonl" "axial-$key.jsonl" "public-$key.jsonl" "$sub/raw.jsonl")
for i in 0 1 2 3; do [[ ${names[i+4]} == "${raw[i]}" ]] || exit 2; done
for family in exchange anchor partners co_phases orbit vacancy anrl; do
    path=${names[4+${#raw[@]}]}
    [[ "$path" == "$family-$key/raw.jsonl" || "$path" == "pool-raw-$key/$family.jsonl" ]] || exit 2
    raw+=("$path")
done
out="reconsider-$key"
mkdir "$out"
sha256sum "$fit" "$primary" "$inputs"/{samples.json,profiles.npz} "$protected/frozen.sha256" \
    "$protected/final.jsonl" "${raw[@]}" >"$out/frozen.sha256"
python -W ignore -m pxrd.prototypes.reconsider "$inputs" "$fit" "$primary" "$protected/final.jsonl" \
    "$out/final.jsonl" "${raw[@]}"
sha256sum "$out/final.jsonl" >>"$out/frozen.sha256"
sha256sum --check --quiet "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    tag="${bank}reconsider"
    python -W ignore -m pxrd.prototypes.freeze "$out/final.jsonl" --tag "$tag" --evidence "$fit" \
        --fallback "f-$bank.jsonl" "balance-$bank.jsonl" --method balanced --fraction 0.60
    sha256sum --check --quiet "runs/$tag.sha256"
    sha256sum "runs/$tag.sha256"
else
    manifest=$(realpath "$inputs.json")
    previous=$(realpath "$protected/final.jsonl")
    proposal=$(realpath "$out/final.jsonl")
    evidence=$(realpath "$fit")
    (
        if [[ "$bank" == cross ]]; then cd ../afdb; fi
        python -W ignore -m pxrd.prototypes.paired "$manifest" "$previous" "$proposal" "$evidence" \
            --shift "$shift_kind" --workers "$jobs"
    ) >"$out/summary.json"
fi
