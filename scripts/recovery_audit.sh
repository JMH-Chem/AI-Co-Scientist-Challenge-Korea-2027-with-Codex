#!/usr/bin/env bash
# Run only after all arms have been scored. Report aggregates for each shortlist.
set -euo pipefail
reference=$(realpath "${1:?development reference directory}")
tag=${2:?tag}
original=$(realpath "${3:?parent of original W80 results}")
af=$(realpath "${4:?CFID-AFLOW-1 working directory}")
workers=${5:-2}
prior=(W80="$original/retry_w80-results.json" P="$af/af1_mixed-results.json")
check() {
    local path=$1
    shift
    python -m pxrd.refit.audit "$path" "$reference" "$@" --workers "$workers"
}
case "$tag" in
    af)
        for arm in afs_mixed afr_mixed afq_gated afrq_gated; do
            test -s "$arm-results.json"
        done
        check scale-af.jsonl afs_mixed afq_gated --compare "${prior[@]}" > sq-audit.json
        check spectral-af.jsonl afr_mixed --compare "${prior[@]}" > r-audit.json
        check sr-af.jsonl afrq_gated --compare "${prior[@]}" Q=afq_gated-results.json \
            R=afr_mixed-results.json S=afs_mixed-results.json > rq-audit.json
        ;;
    n|extended|j)
        for arm in "${tag}_mixed" "${tag}q_gated" "${tag}rq_gated"; do
            test -s "$arm-results.json"
        done
        prior+=(Q="$af/afq_gated-results.json" RQ="$af/afrq_gated-results.json")
        check "$tag.jsonl" "${tag}_mixed" --compare "${prior[@]}" > "$tag-audit.json"
        prior+=(newP="${tag}_mixed-results.json")
        check "scale-$tag.jsonl" "${tag}q_gated" --compare "${prior[@]}" > "${tag}q-audit.json"
        check "sr-$tag.jsonl" "${tag}rq_gated" --compare "${prior[@]}" \
            newQ="${tag}q_gated-results.json" > "${tag}rq-audit.json"
        ;;
    *) echo "Specify af, n, extended or j" >&2; exit 2;;
esac
