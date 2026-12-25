#!/usr/bin/env bash
# Run in a fresh bank created by replay_bank.sh. No challenge reference,
# scoring interpreter, optional shard or earlier predictions are inputs.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
data=$(realpath "${1:?verified additions directory}")
inputs=$(realpath "${2:?development inputs directory}")
tag=${3:?af, n, extended, j, k, l or x}
mask=$(realpath "${4:?public donor exclusion mask}")
workers=${5:-2}
archive="${tag}window.zip"
case "$tag" in af|n|extended|j|k|l|x) ;; *) exit 2;; esac
[[ "$workers" =~ ^[1-9][0-9]*$ ]] || exit 2
test ! -e runs && test ! -e "$archive" && test ! -e "$archive.partial" || exit 2
printf '%s  %s\n' \
  2cd16b543e0bdc9778b5a1aad92c5b22a6c098cb11db9b67bc67d94893003718 "$mask" \
  226aeced74b114ae5bd01fc48d64e865a421e75040b1f14ca8bbf29def09adfe "$data/precision/frequency.json" \
  7f847944ac725fa23bb7914880100caf7220de24794f853bcd9ab2420d60057e "$data/precision/donor75.json" |
    sha256sum --check --quiet -
bash "$root/replay_predict.sh" "$data" "$inputs" "$tag" fcav "$workers"
bash "$root/balance_predict.sh" "$tag" "$data/precision/frequency.json" "$workers"
bash "$root/substitute_predict.sh" "$tag" fbv "$workers" "$mask"
bash "$root/substitute_predict.sh" "$tag" substitution "$workers" "$mask"
bash "$root/window_study.sh" predict "$tag"
sha256sum --check --quiet "runs/${tag}window.sha256"
python -m pxrd.refit.bundle "runs/${tag}window" "runs/${tag}window.sha256" "$archive"
sha256sum "$archive" "runs/${tag}window.sha256"
