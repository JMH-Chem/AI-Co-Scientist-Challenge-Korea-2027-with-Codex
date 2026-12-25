#!/usr/bin/env bash
# Input-only public co-phase changes, followed by a frozen paired comparison.
set -euo pipefail
part=${1:?tune, test or predict}
bank=${2:?full, miss, cross, n or j}
jobs=${3:-1}
case "$part" in
    tune|test)
        key="$part-$bank"
        sub="substitute-$key"
        fit="$part-metric-$bank.jsonl"
        inputs="split/$part"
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
        for stage in rm fb window; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
        inputs=pxrd-challenge/inputs
        key="$bank"
        fit="rm-$bank.jsonl"
        sub="substitution-$bank" ;;
    *) exit 2 ;;
esac
control="window-$key"
old="$control/final.jsonl"
out="rejoin-$key"
files=("cubic-$key.jsonl" "axial-$key.jsonl" "public-$key.jsonl" "$sub/raw.jsonl")
sha256sum --quiet --check "$control/frozen.sha256"
mkdir "$out"
for path in "$fit" "$old" "${files[@]}"; do
    line=$(sha256sum "$path")
    grep -Fqx "$line" "$control/frozen.sha256"
    echo "$line" >> "$out/frozen.sha256"
done
python -W ignore -m pxrd.prototypes.rejoin "$inputs" "$fit" "$old" "$out/final.jsonl" "${files[@]}"
sha256sum "$out/final.jsonl" >>"$out/frozen.sha256"
sha256sum --quiet --check "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    tag="${bank}rejoin"
    python -W ignore -m pxrd.prototypes.freeze "$out/final.jsonl" --fraction 0.60 --tag "$tag" \
        --evidence "$fit" --fallback "f-$bank.jsonl" "balance-$bank.jsonl" --method balanced
    sha256sum --check --quiet "runs/$tag.sha256"
    sha256sum "runs/$tag.sha256"
else
    manifest=$(realpath "$inputs.json")
    baseline=$(realpath "$old")
    candidate=$(realpath "$out/final.jsonl")
    original=$(realpath "$fit")
    (
        if [[ "$bank" == cross ]]; then cd ../afdb; fi
        python -W ignore -m pxrd.prototypes.paired "$manifest" "$baseline" "$candidate" "$original" \
            --shift "$shift_kind" --workers "$jobs"
    ) > "$out/summary.json"
fi
