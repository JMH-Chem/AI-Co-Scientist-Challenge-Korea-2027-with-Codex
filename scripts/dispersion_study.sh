#!/usr/bin/env bash
# Apply a detector-based correction to frozen, close candidate mixtures.
set -euo pipefail
bank=${1:?split, separate, faint, simplex or cohort}
part=${2:?tune or test}
jobs=${3:-1}
case "$part" in tune|test) ;; *) exit 2;; esac
mode=${4:-dispersion}
extra=()
case "$mode" in
    dispersion) ;;
    smooth) extra=(--smooth) ;;
    profile|caglioti|trend|crowding|voigt|texture|rings) extra=(--instrument "$mode") ;;
    *) exit 2 ;;
esac
out="$mode-$bank-$part"
case "$bank" in
    simplex|cohort)
        stem="$bank/$part-run/f"
        sha256sum --quiet --check "density-$bank-$part/frozen.sha256"
        choices="density-$bank-$part/features.jsonl";;
    split|separate|faint)
        sha256sum --quiet --check "choice/$part.sha256"
        choices="choice/$bank-$part.jsonl"
        case "$bank" in
            split) stem="fit-$part-nominal-base";;
            separate) stem="fit-$part-nominal";;
            faint) stem="faint/$part-run/f";;
        esac;;
    *) exit 2;;
esac
mkdir "$out"
sha256sum "$stem.jsonl" "$choices" >"$out/frozen.sha256"
python -W ignore -m pxrd.refit.dispersion "$bank/$part" "$stem.jsonl" "$choices" \
    "$out/decision.jsonl" --workers "$jobs" "${extra[@]}"
sha256sum "$out/decision.jsonl" >>"$out/frozen.sha256"
sha256sum --quiet --check "$out/frozen.sha256"
python -W ignore -m pxrd.refit.paired "$bank/$part.json" "$stem.jsonl" \
    --arm balanced "$out/decision.jsonl" balanced --arm "$mode" "$out/decision.jsonl" "$mode" \
    --workers "$jobs" > "$out/paired.json"
