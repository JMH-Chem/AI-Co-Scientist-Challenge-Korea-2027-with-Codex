#!/usr/bin/env bash
# Apply a frozen other-observation correction. Only the last command has labels.
set -euo pipefail
bank=$1
part=$2
jobs=${3:-1}
mode=${4:-compare}
case "$mode" in compare|features) ;; *) exit 2;; esac
case "$part" in tune|test) ;; *) exit 2;; esac
out="density-$bank-$part"
mkdir "$out"
case "$bank" in
    simplex|cohort)
        stem="$bank/$part-run/f"
        sha256sum --quiet --check "balance-$bank-$part/frozen.sha256"
        features="$out/features.jsonl"
        prior="support-$bank-$part"
        if [[ "$bank" == simplex && -f "$prior/frozen.sha256" ]]; then
            # support_study uses exactly the same choice extraction. Require
            # the named fit and feature file in its validated manifest.
            sha256sum --quiet --check "$prior/frozen.sha256"
            for input in "$stem.jsonl" "$prior/features.jsonl"; do
                grep -Fqx "$(sha256sum "$input")" "$prior/frozen.sha256"
            done
            cp "$prior/features.jsonl" "$features"
            cmp "$features" "$prior/features.jsonl"
        else
            python -W ignore -m pxrd.refit.choice "$bank/$part" "$stem.jsonl" "$stem-pred.jsonl" \
                frequency.json "$features" --compare "balance-$bank-$part/choices.jsonl" \
                --workers "$jobs"
        fi;;
    split|separate|faint)
        sha256sum --quiet --check "choice/$part.sha256"
        features="choice/$bank-$part.jsonl"
        case "$bank" in
            split) stem="fit-$part-nominal-base";;
            separate) stem="fit-$part-nominal";;
            faint) stem="faint/$part-run/f";;
        esac;;
    *) exit 2;;
esac
if [[ "$mode" == features ]]; then
    # Other registered comparisons may still need frozen features when a
    # density study has stopped at tuning. Do not read synthetic test labels.
    sha256sum "$stem.jsonl" "$features" > "$out/frozen.sha256"
    sha256sum --quiet --check "$out/frozen.sha256"
    exit 0
fi
python -m pxrd.refit.density "$features" "$out/decision.jsonl"
sha256sum "$out/decision.jsonl" "$stem.jsonl" "$features" > "$out/frozen.sha256"
sha256sum --quiet --check "$out/frozen.sha256"
python -W ignore -m pxrd.refit.paired "$bank/$part.json" "$stem.jsonl" \
    --arm balanced "$out/decision.jsonl" balanced --arm density "$out/decision.jsonl" density \
    --workers "$jobs" > "$out/paired.json"
