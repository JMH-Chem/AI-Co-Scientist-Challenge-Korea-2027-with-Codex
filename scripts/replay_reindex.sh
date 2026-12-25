#!/usr/bin/env bash
# Re-index only the previously generated phase. No scoring step or reference.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
bank=${1:?n or j}
prior=${2:?registered SHA-256 of the RECONSIDER file list}
workers=${3:-1}
[[ $# -le 3 && "$workers" =~ ^[1-9][0-9]*$ && "$prior" =~ ^[0-9a-f]{64}$ ]] || exit 2
case "$bank" in
    n) database=b8034e8e37ee3221475c4b14d78bf1ad620bf6c191d3c89ba5cde037234a7fb4 ;;
    j) database=4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb ;;
    *) exit 2 ;;
esac
tag="${bank}reindex"
out="reindex-$bank"
before="runs/${bank}reconsider.sha256"
for item in pxrd-challenge/reference "$out" "runs/$tag" "runs/$tag.sha256" "$tag.zip" "$tag.zip.partial"; do
    if [[ -e "$item" || -L "$item" ]]; then
        echo "Unexpected file in RECONSIDER replay: $item" >&2
        exit 2
    fi
done
samples=pxrd-challenge/inputs/samples.json
profiles=pxrd-challenge/inputs/profiles.npz
printf '%s  %s\n' \
    "$database" union.sha256 "$prior" "$before" \
    b47407f23fa5d0f13e8f3119dd2ab962cad049d12dae739331de168a4d066af7 "$samples" \
    087821c0038a6fcde1d460bf52a68546b491a44d60423cbfdaf1825bac27bb09 "$profiles" |
    sha256sum --quiet --check -
(cd .. && sha256sum --quiet --check "$repo/docs/reindex-inputs.sha256")
sha256sum --quiet --check union.sha256
sha256sum --quiet --check "$before"
for file in "rm-$bank.jsonl" "reconsider-$bank/final.jsonl" "f-$bank.jsonl" "balance-$bank.jsonl"; do
    grep -Fqx "$(sha256sum "$file")" "$before"
done
bash "$repo/scripts/joint_study.sh" predict "$bank" "$workers" reindex
python -m pxrd.refit.bundle "runs/$tag" "runs/$tag.sha256" "$tag.zip"
record="$out/replay.sha256"
sha256sum union.sha256 "$before" "$out/frozen.sha256" "runs/$tag.sha256" "$tag.zip" > "$record"
sha256sum --quiet --check "$record"
sha256sum "$record" "runs/$tag.sha256" "$tag.zip"
