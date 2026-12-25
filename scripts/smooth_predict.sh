#!/usr/bin/env bash
# Only after both synthetic splits pass. All arguments and decisions are input-only.
set -euo pipefail
frequency=$(realpath "${1:?frozen public frequency file}")
jobs=${2:-1}
bank=${3:-n}
case "$bank" in n|j) ;; *) exit 2 ;; esac
[[ "$jobs" =~ ^[1-9][0-9]*$ ]] || exit 2
expected=226aeced74b114ae5bd01fc48d64e865a421e75040b1f14ca8bbf29def09adfe
printf '%s  %s\n' "$expected" "$frequency" | sha256sum --quiet --check -
for arm in "${bank}"{f,fb,window}; do
    sha256sum --quiet --check "runs/$arm.sha256"
done
sha256sum --quiet --check window-${bank}/frozen.sha256
out=smooth-${bank}
mkdir "$out"
sha256sum f-${bank}.jsonl f-${bank}-pred.jsonl balance-${bank}.jsonl window-${bank}/final.jsonl "$frequency" >"$out/frozen.sha256"
python -W ignore -m pxrd.refit.choice pxrd-challenge/inputs f-${bank}.jsonl f-${bank}-pred.jsonl \
    "$frequency" "$out/features.jsonl" --compare balance-${bank}.jsonl --arm balanced --workers "$jobs"
python -W ignore -m pxrd.refit.dispersion pxrd-challenge/inputs f-${bank}.jsonl "$out/features.jsonl" \
    "$out/decision.jsonl" --workers "$jobs" --smooth
sha256sum "$out/features.jsonl" "$out/decision.jsonl" >>"$out/frozen.sha256"
sha256sum --quiet --check "$out/frozen.sha256"
python -m pxrd.refit.freeze f-${bank}.jsonl "$out/decision.jsonl" ${bank}sm --methods smooth
# WINDOW keeps every indexed structure and its own co-phases. Only change the public fallback.
python -m pxrd.prototypes.freeze window-${bank}/final.jsonl --fraction 0.60 --tag ${bank}smwindow \
    --fallback f-${bank}.jsonl "$out/decision.jsonl" --method smooth
for file in runs/${bank}sm.sha256 runs/${bank}smwindow.sha256 "$out/frozen.sha256"; do
    sha256sum --check --quiet "$file"
    sha256sum "$file"
done
python -m pxrd.refit.changes runs/"${bank}"{fb_balanced,sm_smooth,window,smwindow} > "$out/changes.json"
