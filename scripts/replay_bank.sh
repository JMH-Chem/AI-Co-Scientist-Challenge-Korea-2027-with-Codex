#!/usr/bin/env bash
# Rebuild one working catalogue directly from the public base and staged
# increments. The optional sharing mode keeps the base line file immutable.
set -euo pipefail
base=$(realpath "${1:?original 3983209 directory}")
pieces=$(realpath "${2:?directory with staging/ and precision/}")
dest=$(realpath -m "${3:?new output directory}")
version=${4:?af, n, extended, j or k}
mode=${5:-full}
shards=(aflow1)
case "$version" in
    af) ;;
    n|extended|j|k) shards+=(nomad_final alex_ps alex_scan mp26c) ;;
    *) echo "Unknown catalogue" >&2; exit 2 ;;
esac
if [[ "$version" == extended || "$version" == j ]]; then shards+=(oqmd21 jarvis25 cod_exp); fi
if [[ "$version" == j ]]; then shards+=(nomad_stages nomad_xml nomad_second); fi
if [[ "$version" == k ]]; then shards+=(viva_aflow); fi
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
    if [[ "$version" == j ]]; then sha256sum --quiet --check j-additions.sha256; fi
    if [[ "$version" == k ]]; then sha256sum --quiet --check k-additions.sha256; fi
    for name in "${shards[@]}"; do
        manifest=additions.sha256
        case "$name" in
            nomad_stages|nomad_xml|nomad_second) manifest=j-additions.sha256;;
            viva_aflow) manifest=k-additions.sha256;;
        esac
        for ext in db json lines; do
            test -s "staging/$name.$ext"
            grep -qE "^[0-9a-f]{64}  staging/$name[.]$ext$" "$manifest"
        done
    done
    python -m pxrd.expand.append "$dest" "${shards[@]}" --base "$base" "${extra[@]}"
)
python -m pxrd.expand.integrity "$dest" --base "$base"
