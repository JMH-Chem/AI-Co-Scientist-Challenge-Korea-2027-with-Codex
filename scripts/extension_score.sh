#!/usr/bin/env bash
# Run separately after freezing and recording the new manifests.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
dev=$(realpath "${1:?development package}")
interpreter=${2:?scoring interpreter}
db=${3:?bank tag}
case "$db" in
    af|n|extended) ;;
    *) echo 'Specify af, n or extended' >&2; exit 2;;
esac
shift 3
test "$#" -ge 1
declare -a arms=(--arm F . "${db}f_contrast_wls" --arm FC . "${db}fc")
for suffix in "$@"; do
    case "$suffix" in
        fca|fcag) ;;
        *) echo 'Specify fca or fcag' >&2; exit 2;;
    esac
    sha256sum --quiet --check "runs/$db$suffix.sha256"
done
for suffix in "$@"; do
    tag="$db$suffix"
    env -u PYTHONPATH bash "$root/score_frozen.sh" "$dev" "$interpreter" "runs/$tag.sha256" "$tag"
    arms+=(--arm "${suffix^^}" . "$tag")
done
python -m pxrd.prototypes.report "$dev/reference" "${arms[@]}" > "templates-$db-$suffix.json"
