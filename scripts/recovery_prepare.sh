#!/usr/bin/env bash
# In the original DB folder, prepare a synthetic partition for recovery_compare.sh.
# No development labels are used. A previous unmasked P fit must already exist.
set -euo pipefail
name=${1:?Use tune or test}
workers=${2:-2}
case "$name" in
    tune|test) ;;
    *) echo "Use a synthetic tune or test partition." >&2; exit 2;;
esac
test -f "$name"1.jsonl
test -f "$name"1-pred.jsonl
test -f "$name"1-pred.probs
for ext in .jsonl -pred.jsonl -pred.probs; do
    ln -s "${name}1$ext" "$name-base-full$ext"
done
python -m pxrd.refit.withhold split "$name" "$name-base-miss.jsonl" --workers "$workers"
for kind in miss full; do
    omit=()
    if [[ "$kind" == miss ]]; then
        omit+=(--omit)
        python -m pxrd.refit.select train1.jsonl split/train.json "$name-base-miss.jsonl" \
            "$name-base-miss-pred.jsonl"
    fi
    python -m pxrd.refit.rescue "split/$name" "$name-base-$kind.jsonl" "$name-scale-$kind.jsonl" \
        --workers "$workers" "${omit[@]}"
    python -m pxrd.refit.guard "$name-base-$kind.jsonl" "$name-scale-$kind.jsonl" "$name-guard-$kind.jsonl"
    for treatment in scale guard; do
        source="$name-$treatment-$kind"
        python -m pxrd.refit.select train1.jsonl split/train.json "$source.jsonl" "$source-pred.jsonl"
    done
done
