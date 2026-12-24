#!/usr/bin/env bash
# Rebuild one working catalogue directly from the public base and staged
# increments. The optional sharing mode keeps the base line file immutable.
set -euo pipefail
base=$(realpath "${1:?original 3983209 directory}")
pieces=$(realpath "${2:?directory with staging/ and precision/}")
dest=$(realpath -m "${3:?new output directory}")
version=${4:?af, n or extended}
mode=${5:-full}
shards=(aflow1)
case "$version" in
    af) ;;
    n|extended) shards+=(nomad_final alex_ps alex_scan mp26c) ;;
    *) echo "Unknown catalogue" >&2; exit 2 ;;
esac
if [[ "$version" == extended ]]; then shards+=(oqmd21 jarvis25 cod_exp); fi
extra=()
case "$mode" in
    full) ;;
    share) extra+=(--share-lines) ;;
    *) echo "Expected full or share" >&2; exit 2 ;;
esac
test ! -e "$dest" && test ! -e "$dest.partial" || exit 2
(cd "$base" && sha256sum --quiet --check union.sha256)
(
    cd "$pieces"
    sha256sum --quiet --check additions.sha256
    for name in "${shards[@]}"; do
        for ext in db json lines; do
            test -s "staging/$name.$ext"
            grep -qE "^[0-9a-f]{64}  staging/$name[.]$ext$" additions.sha256
        done
    done
    python -m pxrd.expand.append "$dest" "${shards[@]}" --base "$base" "${extra[@]}"
)
python -m pxrd.expand.integrity "$dest" --base "$base"
