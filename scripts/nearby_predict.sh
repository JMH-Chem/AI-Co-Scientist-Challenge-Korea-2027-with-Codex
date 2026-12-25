#!/usr/bin/env bash
# Only for the methods that passed the predefined synthetic comparisons.
# Reuse the exact same input-only near ties for both public-only and WINDOW fits.
set -euo pipefail
bank=${1:?n or j}
method=${2:?support, dispersion, trend, voigt, texture or rings}
workers=${3:-1}
[[ "$workers" =~ ^[1-9][0-9]*$ ]] || exit 2
case "$bank" in
    n) expected=b6bcb8cf54477afcb69b53b16fb3f9a3b344472e9385db2c0326385b972b9bf4 ;;
    j) expected=7103c4faa1c6bbde91640ba2e20e62588ec923e108c652dec6e6872795cb9240 ;;
    *) exit 2 ;;
esac
program=pxrd.refit.dispersion
options=()
case "$method" in
    support) stem="${bank}sup"; program=pxrd.refit.support ;;
    dispersion) stem="${bank}disp" ;;
    trend) stem="${bank}trend"; options=(--instrument trend) ;;
    voigt|texture|rings) stem="${bank}${method}"; options=(--instrument "$method") ;;
    *) exit 2 ;;
esac
nearby="nearby-$bank"
frozen="$nearby/frozen.sha256"
printf '%s  %s\n' "$expected" "$frozen" | sha256sum --quiet --check -
sha256sum --quiet --check "$frozen"
for suffix in f fb window; do sha256sum --quiet --check "runs/$bank$suffix.sha256"; done
fits="f-$bank.jsonl"
features="$nearby/features.jsonl"
indexed="window-$bank/final.jsonl"
for input in "$fits" "$features" "$indexed"; do
    grep -Fqx "$(sha256sum "$input")" "$frozen"
done
out="$method-$bank"
mkdir "$out"
picks="$out/choices.jsonl"
python -W ignore -m "$program" pxrd-challenge/inputs "$fits" "$features" "$picks" \
    --workers "$workers" "${options[@]}"
sha256sum "$frozen" "$features" "$fits" "$indexed" "$picks" >"$out/frozen.sha256"
sha256sum --check --quiet "$frozen"
sha256sum --check --quiet "$out/frozen.sha256"
python -W ignore -m pxrd.refit.freeze "$fits" "$picks" "$stem" --methods "$method"
python -W ignore -m pxrd.prototypes.freeze "$indexed" --fraction 0.60 --tag "${stem}window" \
    --fallback "$fits" "$picks" --method "$method"
for item in "$out/frozen.sha256" "runs/$stem.sha256" "runs/${stem}window.sha256"; do
    sha256sum --check --quiet "$item"
    sha256sum "$item"
done
python -m pxrd.refit.fallback "runs/${bank}fb_balanced" "runs/${stem}_$method" \
    "runs/${bank}window" "runs/${stem}window" >"$out/changes.json"
cat "$out/changes.json"
