#!/usr/bin/env bash
# Frozen P -> calibrated R -> weak-phase candidates. Run on the original DB.
# Only the synthetic train manifest and observations are used here.
set -euo pipefail
part=${1:?split}
jobs=${2:-2}
case "$part" in
    train|tune|test) ;;
    *) echo "Expected a synthetic train, tune or test directory" >&2; exit 2;;
esac
bank=${3:-faint}
case "$bank/$part" in
    faint/*|simplex/tune|simplex/test|cohort/tune|cohort/test) ;;
    *) echo "Unknown synthetic cohort" >&2; exit 2;;
esac
input="$bank/$part"
test -s "$input/profiles.npz"
root="$bank/$part-run"
mkdir "$root"
python -m pxrd.refit.run "$input" "$root/p.jsonl" --retain --workers "$jobs"
python -m pxrd.refit.spectral "$input" "$root/p.jsonl" "$root/r.jsonl" --workers "$jobs"
for arm in p r; do
    python -m pxrd.refit.select train1.jsonl split/train.json "$root/$arm.jsonl" "$root/$arm-pred.jsonl"
done
python -m pxrd.refit.contrast "$input" "$root/r.jsonl" "$root/r-pred.jsonl" \
    "$root/f.jsonl" "$root/f-pred.jsonl" --workers "$jobs"
sha256sum "$root/"*.jsonl > "$root/frozen.sha256"
