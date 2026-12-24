#!/usr/bin/env bash
# Run separately after freezing and recording the new manifests.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
dev=$(realpath "${1:?development package}")
interpreter=${2:?scoring interpreter}
db=${3:?bank tag}
case "$db" in
    af|n|extended|j) ;;
    *) echo 'Specify af, n, extended or j' >&2; exit 2;;
esac
shift 3
test "$#" -ge 1
declare -a arms=(--arm F . "${db}f_contrast_wls" --arm FC . "${db}fc")
if [[ "$1" != fca && -s "${db}fca-results.json" ]]; then
    sha256sum --quiet --check "runs/${db}fca.sha256"
    arms+=(--arm FCA . "${db}fca")
fi
if [[ "$1" == fcav && -s "${db}fcat-results.json" ]]; then
    sha256sum --quiet --check "runs/${db}fcat.sha256"
    arms+=(--arm FCAT . "${db}fcat")
fi
for suffix in "$@"; do
    case "$suffix" in
        fca|fcag|fcat|fcav) ;;
        *) echo 'Specify fca, fcag, fcat or fcav' >&2; exit 2;;
    esac
    sha256sum --quiet --check "runs/$db$suffix.sha256"
done
for suffix in "$@"; do
    tag="$db$suffix"
    env -u PYTHONPATH bash "$root/score_frozen.sh" "$dev" "$interpreter" "runs/$tag.sha256" "$tag"
    arms+=(--arm "${suffix^^}" . "$tag")
done
python -m pxrd.prototypes.report "$dev/reference" "${arms[@]}" > "templates-$db-$suffix.json"
