#!/usr/bin/env bash
# Score each previously frozen arm with the original challenge package.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
package=$(realpath "${1:?original challenge directory}")
interpreter=${2:?scorer Python interpreter}
base=${3:?database tag}
case "$base" in
    af)
        tags=(afs afr afq afrq)
        methods=(mixed mixed gated gated)
        ;;
    n|extended|j)
        tags=("$base" "${base}q" "${base}rq")
        methods=(mixed gated gated)
        ;;
    *) echo "Unknown comparison" >&2; exit 2;;
esac
for tag in "${tags[@]}"; do
    sha256sum --quiet --check "runs/$tag.sha256"
    sha256sum "runs/$tag.sha256"
done
for i in "${!tags[@]}"; do
    tag=${tags[$i]}
    name="${tag}_${methods[$i]}"
    env -u PYTHONPATH bash "$root/score_frozen.sh" "$package" "$interpreter" "runs/$tag.sha256" "$name"
done
