#!/usr/bin/env bash
# Evaluate only after logging the manifests. The summary includes generated
# cells and compares them with the same bank's unmodified gated RM prediction.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
dev=$(realpath "${1:?development package}")
interpreter=${2:?scoring interpreter}
db=${3:?bank tag}
case "$db" in
    af|n|extended|j) ;;
    *) echo 'Specify af, n, extended or j' >&2; exit 2;;
esac
for suffix in rm f c fc; do
    sha256sum --check --quiet "runs/$db$suffix.sha256"
done
test -s "${db}rm_gated-results.json"
for suffix in f c fc; do
    tag="$db$suffix"
    if [[ "$suffix" == f ]]; then tag="${tag}_contrast_wls"; fi
    env -u PYTHONPATH bash "$root/score_frozen.sh" "$dev" "$interpreter" "runs/$db$suffix.sha256" "$tag"
done
python -m pxrd.prototypes.report "$dev/reference" --arm RM . "${db}rm_gated" \
    --arm F . "${db}f_contrast_wls" --arm C . "${db}c" --arm FC . "${db}fc" > "indexed-$db.json"
