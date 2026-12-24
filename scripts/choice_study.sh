#!/usr/bin/env bash
# Only the training step opens the synthetic training targets. Apply and
# freeze all choices prior to any paired evaluation of the three simulators.
set -euo pipefail
part=${1:?train, tune, or test}
jobs=${2:-1}
case "$part" in train|tune|test) ;; *) exit 2;; esac
sha256sum --quiet --check "choice/$part.sha256"
if [[ "$part" == train ]]; then
    python -W ignore -m pxrd.refit.logit choice/faint-train.jsonl choice/model.json --train faint/train.json
    sha256sum choice/model.json > choice/model.sha256
    exit
fi
sha256sum --check --quiet choice/model.sha256
for bank in separate split faint; do
    python -m pxrd.refit.logit "choice/$bank-$part.jsonl" "choice/$bank-$part-pred.jsonl" \
        --model choice/model.json
done
sha256sum choice/*-"$part"-pred.jsonl > "choice/$part-pred.sha256"
sha256sum --check --quiet "choice/$part-pred.sha256"
for bank in separate split faint; do
    case "$bank" in
        faint) prev="faint/$part-run/f";;
        separate) prev="fit-$part-nominal";;
        split) prev="fit-$part-nominal-base";;
    esac
    options=()
    for key in balanced f observations structure combined;do
        options+=(--arm "$key" "choice/$bank-$part-pred.jsonl" "$key")
    done
    python -W ignore -m pxrd.refit.paired "$bank/$part.json" "$prev.jsonl" \
        "${options[@]}" --workers "$jobs" > "choice/$bank-$part-summary.json"
done
