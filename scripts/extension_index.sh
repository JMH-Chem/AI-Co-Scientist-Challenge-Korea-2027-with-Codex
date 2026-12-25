#!/usr/bin/env bash
# One additional search at a time, using RM for all residuals and F as fallback.
set -euo pipefail
db=${1:?bank tag}
family=${2:?family}
workers=${3:-2}
case "$db" in
    af|n|extended|j|k|l|x) ;;
    *) echo 'Specify af, n, extended, j, k, l or x' >&2; exit 2;;
esac
prior=("cubic-$db.jsonl")
extra=()
search="$family"
case "$family" in
    axial) suffix=fca ;;
    refined)
        suffix=fcav
        sha256sum --quiet --check "runs/${db}fcat.sha256" ;;
    public|confirmed)
        suffix=fcag
        search=public
        if [[ "$family" == confirmed ]]; then suffix=fcat; fi
        prior+=("axial-$db.jsonl")
        extra=(--donors "${4:?public template file}")
        expected=7f847944ac725fa23bb7914880100caf7220de24794f853bcd9ab2420d60057e
        printf '%s  %s\n' "$expected" "$4" | sha256sum --quiet --check -
        sha256sum --quiet --check "runs/${db}fca.sha256" ;;
    *) echo 'Specify axial, public, confirmed or refined' >&2; exit 2;;
esac
for arm in rm f fc; do sha256sum --quiet --check "runs/$db$arm.sha256"; done
tag="$db$suffix"
if [[ "$family" == refined ]]; then
    python -W ignore -m pxrd.prototypes.relax pxrd-challenge/inputs "rm-$db.jsonl" \
        "trust-$db.jsonl" "sites-$db.jsonl" {cubic,axial,public}-"$db".jsonl --workers "$workers"
    proposals=("sites-$db.jsonl")
else
    python -m pxrd.prototypes.complete pxrd-challenge/inputs "rm-$db.jsonl" "rm-$db-final.jsonl" \
        "$search-$db.jsonl" --family "$search" --workers "$workers" "${extra[@]}"
    proposals=("${prior[@]}" "$search-$db.jsonl")
fi
if [[ "$family" == confirmed ]]; then
    python -m pxrd.prototypes.confirm pxrd-challenge/inputs "rm-$db.jsonl" \
        "$search-$db.jsonl" "trust-$db.jsonl" --primary "${prior[@]}"
    proposals=("trust-$db.jsonl")
fi
python -m pxrd.prototypes.freeze "${proposals[@]}" --tag "$tag" \
    --fallback "f-$db.jsonl" "f-$db-pred.jsonl"
sha256sum --quiet --check "runs/$tag.sha256"
sha256sum "runs/$tag.sha256"
