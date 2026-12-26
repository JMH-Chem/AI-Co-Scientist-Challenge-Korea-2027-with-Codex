#!/usr/bin/env bash
# Set up a fresh, formula-disjoint J trial with only registered public source files.
set -euo pipefail
umask 077
[[ "$#" == 2 ]] || exit 2
source_root=$(realpath -e -- "$1")
dest=$(realpath -e -- "$2")
[[ "$dest" != "$source_root" ]] || exit 2
cd "$dest"
for item in precision staging additions.sha256 j-additions.sha256; do
    [[ ! -e "$item" && ! -L "$item" ]] || exit 2
done
# Check the list itself before using any of its paths.
(
    cd "$source_root"
    sha256sum --check --quiet - <<'SHA'
58d81cb77986e2b4cbadcb11f08c486a296cfcc7dff31d8938d3f4a02049548f  additions.sha256
12aceaa6d515e3357755dac900d01eddfba51e5945d4dd52a099c5c70cc38007  j-additions.sha256
SHA
)
link_input() {
    local file=$1
    [[ -f "$source_root/$file" && ! -L "$source_root/$file" ]] || exit 2
    ln -- "$source_root/$file" "$file"
}
mkdir precision staging
mkdir precision/split
for list in additions.sha256 j-additions.sha256; do
    link_input "$list"
    while read -r hash file; do
        [[ "$hash" =~ ^[0-9a-f]{64}$ && "$file" != *..* ]] || exit 2
        case "$file" in
            staging/*|precision/*) link_input "$file" ;;
            *) exit 2 ;;
        esac
    done < "$list"
done
sha256sum --check --quiet additions.sha256 j-additions.sha256
for file in donor-mask.bin anrl.json alex.json ordered.json axis-templates.json variants.json wyckoff.json; do
    link_input "precision/$file"
done
