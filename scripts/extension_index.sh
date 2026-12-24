#!/usr/bin/env bash
# One additional search at a time, using RM for all residuals and F as fallback.
set -euo pipefail
db=${1:?bank tag}
family=${2:?family}
workers=${3:-2}
case "$db" in
    af|n|extended) ;;
    *) echo 'Specify af, n or extended' >&2; exit 2;;
esac
prior=("cubic-$db.jsonl")
extra=()
case "$family" in
    axial) suffix=fca ;;
    public)
        suffix=fcag
        prior+=("axial-$db.jsonl")
        extra=(--donors "${4:?public template file}")
        sha256sum --quiet --check "runs/${db}fca.sha256" ;;
    *) echo 'Specify axial or public' >&2; exit 2;;
esac
for arm in rm f fc; do sha256sum --quiet --check "runs/$db$arm.sha256"; done
tag="$db$suffix"
python -m pxrd.prototypes.complete pxrd-challenge/inputs "rm-$db.jsonl" "rm-$db-final.jsonl" \
    "$family-$db.jsonl" --family "$family" --workers "$workers" "${extra[@]}"
python -m pxrd.prototypes.freeze "${prior[@]}" "$family-$db.jsonl" --tag "$tag" \
    --fallback "f-$db.jsonl" "f-$db-pred.jsonl"
sha256sum --quiet --check "runs/$tag.sha256"
sha256sum "runs/$tag.sha256"
