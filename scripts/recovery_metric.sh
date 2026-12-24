#!/usr/bin/env bash
# In the original working directory after recovery_compare.sh for this split.
set -euo pipefail
split=${1:?Use tune or test}
workers=${2:-2}
case "$split" in
    tune|test) ;;
    *) echo "Use synthetic data only" >&2; exit 2;;
esac
action=${3:-prepare}
root="m-$split"
qargs=()
for mode in full miss; do
    mask=()
    if [[ "$mode" == miss ]]; then mask+=(--omit); fi
    path="$split-metric-$mode"
    if [[ "$action" == prepare ]]; then
        python -m pxrd.refit.elastic "split/$split" "$split-scale-$mode.jsonl" "$path.jsonl" \
            --cap 5 --workers "$workers" "${mask[@]}"
        python -m pxrd.refit.select train1.jsonl split/train.json "$path.jsonl" "$path-pred.jsonl"
    elif [[ "$action" != reuse ]]; then
        echo "Choose prepare or reuse" >&2
        exit 2
    fi
    test -s "$path-pred.probs"
    qargs+=(--predict "$path.jsonl" "$path-pred.probs" "$root/$mode.jsonl")
done
mkdir -- "$root"
python -m pxrd.refit.robust train1.jsonl train-missing.jsonl split/train.json "${qargs[@]}"
for mode in full miss; do
    mask=()
    if [[ "$mode" == miss ]]; then mask+=(--masked); fi
    path="$split-metric-$mode"
    python -m pxrd.refit.paired "split/$split.json" "$path.jsonl" "${mask[@]}" \
        --arm Q "q-$split/scale-$mode.jsonl" gated --arm M "$root/$mode.jsonl" gated \
        --arm MP "$path-pred.jsonl" mixed --workers "$workers" > "$root/$mode.json"
done
