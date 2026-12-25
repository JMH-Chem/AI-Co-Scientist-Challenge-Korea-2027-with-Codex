#!/usr/bin/env bash
# Continue a clean development replay from WINDOW. No reference or score input.
# Seven auxiliary generators must be computed in this directory on this run.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
bank=${1:?n, j or x}
window=${2:?registered SHA-256 of the WINDOW file list}
workers=${3:-1}
[[ $# -le 3 && "$workers" =~ ^[1-9][0-9]*$ && "$window" =~ ^[0-9a-f]{64}$ ]] || exit 2
case "$bank" in
    n) database=b8034e8e37ee3221475c4b14d78bf1ad620bf6c191d3c89ba5cde037234a7fb4 ;;
    j) database=4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb ;;
    x) database=9d7c8aedeb718d8b91ddfea83f8eb4744f9f26845b500509bbbcf0992b40441f ;;
    *) exit 2 ;;
esac
tag="${bank}reconsider"
archive="$tag.zip"
families=(exchange anchor partners co_phases orbit vacancy anrl)
for item in "${families[@]}" pool-raw protected reconsider; do
    if [[ -e "$item-$bank" || -L "$item-$bank" ]]; then
        echo "Expected a clean WINDOW replay, found $item-$bank" >&2
        exit 2
    fi
done
for item in "$archive" "$archive.partial" "runs/$bank"{protected,reconsider}{,.sha256}; do
    [[ ! -e "$item" && ! -L "$item" ]] || exit 2
done
inputs=pxrd-challenge/inputs
[[ ! -e pxrd-challenge/reference && ! -L pxrd-challenge/reference ]] || exit 2
files=(union.sha256 "runs/${bank}window.sha256" "$inputs"/{samples.json,profiles.npz}
       ../precision/{donor-mask.bin,anrl.json})
expected=(
    "$database" "$window"
    b47407f23fa5d0f13e8f3119dd2ab962cad049d12dae739331de168a4d066af7
    087821c0038a6fcde1d460bf52a68546b491a44d60423cbfdaf1825bac27bb09
    2cd16b543e0bdc9778b5a1aad92c5b22a6c098cb11db9b67bc67d94893003718
    57111dd924f608fe0498efadf4bf7fa1b87301d66ddf64bc6dff2953c7254015
)
for i in "${!files[@]}"; do
    printf '%s  %s\n' "${expected[i]}" "${files[i]}" | sha256sum --quiet --check -
done
sha256sum --quiet --check union.sha256
for action in prepare protect; do
    bash "$repo/scripts/pool_study.sh" predict "$bank" "$workers" "$action"
done
bash "$repo/scripts/reconsider_study.sh" predict "$bank" "$workers"
for family in "${families[@]}"; do
    manifest="pool-raw-$bank/$family.sha256"
    sha256sum --quiet --check "$manifest"
    files+=("$manifest")
done
for list in "protected-$bank/frozen.sha256" "reconsider-$bank/frozen.sha256" \
            "runs/${bank}protected.sha256" "runs/$tag.sha256"; do
    sha256sum --quiet --check "$list"
    files+=("$list")
done
python -m pxrd.refit.bundle "runs/$tag" "runs/$tag.sha256" "$archive"
record="reconsider-$bank/replay.sha256"
sha256sum "${files[@]}" "$archive" > "$record"
sha256sum --quiet --check "$record"
sha256sum "$record" "runs/$tag.sha256" "$archive"
