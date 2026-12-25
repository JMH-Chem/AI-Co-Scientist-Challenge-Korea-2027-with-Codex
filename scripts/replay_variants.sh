#!/usr/bin/env bash
# Compare the additional anonymous donor structures with a fixed REINDEX export.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
bank=${1:?n or j}
workers=${2:-1}
[[ $# -le 2 && "$workers" =~ ^[1-9][0-9]*$ ]] || exit 2
case "$bank" in
    n)
        database=b8034e8e37ee3221475c4b14d78bf1ad620bf6c191d3c89ba5cde037234a7fb4
        prior=1fa4bda16237e5976339a1231826cc5737200877bd00214c758a755f2c15b488
        result=8122b5d13f0945c9d242b342159f0f0d7bf4bf0c99059eb6c5d2e0f978dfbd9f
        zip=75b2a9aecee5aabeeaea3689df9ece41e6773ca4467783536900181608063a1c ;;
    j)
        database=4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb
        prior=a3c374c48baf4214f71d746aaf42191d1574871af94f1e234e6edc1d4903a1ef
        result=3595c02c2928c30545bc8c8c747770179b4d321579d8821c0d4ef65029eed685
        zip=18b8e6d6340b7d9f9284a2b89e2e31da2ce63b267a8d7e475432c2480a3ad50b ;;
    *) exit 2 ;;
esac
before="runs/${bank}reindex.sha256"
tag="${bank}variants"
out="variants-$bank"
for item in pxrd-challenge/reference "$out" "runs/$tag" "runs/$tag.sha256" "$tag.zip" "$tag.zip.partial"; do
    if [[ -e "$item" || -L "$item" ]]; then
        echo "Unexpected file in REINDEX replay: $item" >&2
        exit 2
    fi
done
printf '%s  %s\n' \
    "$database" union.sha256 "$prior" "$before" \
    b47407f23fa5d0f13e8f3119dd2ab962cad049d12dae739331de168a4d066af7 pxrd-challenge/inputs/samples.json \
    087821c0038a6fcde1d460bf52a68546b491a44d60423cbfdaf1825bac27bb09 pxrd-challenge/inputs/profiles.npz \
    55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3 ../precision/variants.json |
    sha256sum --quiet --check -
(cd .. && sha256sum --quiet --check "$repo/docs/reindex-inputs.sha256")
sha256sum --quiet --check union.sha256 "$before"
for file in "rm-$bank.jsonl" "reindex-$bank/final.jsonl" "f-$bank.jsonl" "balance-$bank.jsonl"; do
    grep -Fqx "$(sha256sum "$file")" "$before"
done
bash "$repo/scripts/joint_study.sh" predict "$bank" "$workers" variants
python -m pxrd.refit.bundle "runs/$tag" "runs/$tag.sha256" "$tag.zip"
printf '%s  %s\n' "$result" "runs/$tag.sha256" "$zip" "$tag.zip" | sha256sum --quiet --check -
record="$out/replay.sha256"
sha256sum union.sha256 "$before" "$out/frozen.sha256" "runs/$tag.sha256" "$tag.zip" > "$record"
sha256sum --quiet --check "$record"
sha256sum "$record" "runs/$tag.sha256" "$tag.zip"
