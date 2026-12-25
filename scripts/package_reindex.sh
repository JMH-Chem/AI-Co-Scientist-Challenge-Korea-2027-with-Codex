#!/usr/bin/env bash
# Run next to precision/. Copy only the five digest-pinned, non-evaluation files.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
target=$(realpath -m "${1:?new .tar.zst file}")
license=/usr/share/common-licenses/Apache-2.0
[[ $# -eq 1 && -s "$license" && ! -e "$target" && ! -L "$target" ]] || exit 2
files=(precision/donor-mask.bin precision/{anrl,ordered,axis-templates,alex}.json)
for file in "${files[@]}"; do
    [[ -f "$file" && ! -L "$file" ]] || exit 2
done
sha256sum "${files[@]}" | cmp - "$repo/docs/reindex-inputs.sha256"
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
tar -I 'zstd -q -3 -T1' --mtime='2026-12-25 00:00:00Z' --owner=0 --group=0 \
    --numeric-owner --mode='u=rw,go=' -cf "$tmp/templates.tar.zst" "${files[@]}" \
    -C "$repo/docs" reindex-inputs.sha256 reindex-sources.md -C "$(dirname "$license")" Apache-2.0
(
    cd "$tmp"
    tar --zstd -xf templates.tar.zst
    cmp "$license" Apache-2.0
    cmp "$repo/docs/reindex-sources.md" reindex-sources.md
    cmp "$repo/docs/reindex-inputs.sha256" reindex-inputs.sha256
    sha256sum --quiet --check reindex-inputs.sha256
)
(set -C; cat "$tmp/templates.tar.zst" > "$target")
cmp "$tmp/templates.tar.zst" "$target"
sha256sum "$target"
