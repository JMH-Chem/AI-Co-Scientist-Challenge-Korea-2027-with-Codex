#!/usr/bin/env bash
# Freeze additions against VARIANTS before opening synthetic reference manifests.
set -euo pipefail
part=${1:?tune or test}
bank=${2:?full, miss or cross}
jobs=${3:-1}
case "$part" in tune|test) ;; *) exit 2 ;; esac
case "$bank" in
    full) mask=none ;;
    miss) mask=single ;;
    cross) mask=source ;;
    *) exit 2 ;;
esac
inputs="split/$part"
fit="$part-metric-$bank.jsonl"
if [[ "$mask" == source ]]; then
    inputs="../afdb/cross/$part"
    fit="cross-$part-scale.jsonl"
fi
base="variants-$part-$bank"
out="extra-$part-$bank"
previous="$base/final.jsonl"
sha256sum --check --quiet "$base/frozen.sha256"
for path in "$fit" "$previous" "$inputs"/{samples.json,profiles.npz}; do
    grep -Fqx "$(sha256sum "$path")" "$base/frozen.sha256"
done
mkdir "$out"
sha256sum "$fit" "$previous" "$base/frozen.sha256" "$inputs"/{samples.json,profiles.npz} > "$out/frozen.sha256"
python -W ignore -m pxrd.refit.extra "$inputs" "$fit" "$previous" "$out/final.jsonl" --workers "$jobs"
sha256sum "$out/final.jsonl" >> "$out/frozen.sha256"
sha256sum --check --quiet "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
manifest=$(realpath "$inputs.json")
old=$(realpath "$previous")
proposal=$(realpath "$out/final.jsonl")
evidence=$(realpath "$fit")
(
    if [[ "$mask" == source ]]; then cd ../afdb; fi
    python -W ignore -m pxrd.refit.extra_score "$manifest" "$old" "$proposal" "$evidence" \
        --shift "$mask" --workers "$jobs"
) > "$out/summary.json"
