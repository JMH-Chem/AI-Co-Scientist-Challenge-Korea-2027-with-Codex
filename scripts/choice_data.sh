#!/usr/bin/env bash
# No targets are passed to the contrast extraction stage.
set -euo pipefail
part=${1:?train, tune, or test}
jobs=${2:-1}
case "$part" in
    train) banks=(faint) ;;
    tune|test) banks=(separate split faint) ;;
    *) exit 2;;
esac
mkdir -p choice
for bank in "${banks[@]}"; do
    case "$bank" in
        faint) prev="faint/$part-run/f"; sha256sum --check --quiet "faint/$part-run/frozen.sha256";;
        separate) prev="fit-$part-nominal";;
        split) prev="fit-$part-nominal-base";;
    esac
    check=()
    if [[ "$part" != train ]]; then
        sha256sum --quiet --check "balance-$bank-$part/frozen.sha256"
        check+=(--compare "balance-$bank-$part/choices.jsonl")
    fi
    python -W ignore -m pxrd.refit.choice "$bank/$part" "$prev.jsonl" "$prev-pred.jsonl" frequency.json \
        "choice/$bank-$part.jsonl" --workers "$jobs" "${check[@]}"
done
sha256sum choice/*-"$part".jsonl > "choice/$part.sha256"
