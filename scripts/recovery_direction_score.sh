#!/usr/bin/env bash
# Verify previously frozen predictions before evaluation.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
dev=$(realpath "${1:?development package}")
interpreter=${2:?scoring interpreter}
tag=${3:?database tag}
case "$tag" in
    af|n|extended|j) ;;
    *) echo 'Specify af, n, extended or j' >&2; exit 2;;
esac
for variant in m rm; do
    sha256sum --check --quiet "runs/$tag$variant.sha256"
    sha256sum "runs/$tag$variant.sha256"
done
for variant in m rm; do
    stem="$tag$variant"
    env -u PYTHONPATH bash "$root/score_frozen.sh" "$dev" "$interpreter" "runs/$stem.sha256" "${stem}_gated"
done
