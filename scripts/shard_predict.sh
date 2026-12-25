#!/usr/bin/env bash
# Apply exactly one validated, independent source to a frozen FBV run.
set -euo pipefail
bank=${1:?af, n, extended or j}
extra=${2:?layers, gnome, mc3d, mp25c, mp_relax, nomad_extra, nomad_oqmd, nomad_mp, lemat_oqmd, viva_aflow, vnomad or vcollections}
workers=${3:-1}
mode=${4:-raw}
case "$bank" in af|n|extended|j) ;; *) exit 2;; esac
case "$extra" in
    layers) sources=(../staging/alex_1d ../staging/alex_2d) ;;
    mp25c|mp_relax|nomad_extra|nomad_oqmd|nomad_mp|lemat_oqmd|viva_aflow|vnomad|vcollections) sources=("../staging/$extra") ;;
    gnome) sources=(../staging/gnome) ;;
    mc3d) sources=(../staging/mc3d_pbe_v1 ../staging/mc3d_pbesol_v1 ../staging/mc3d_pbesol_v2) ;;
    *) exit 2;;
esac
for stage in rm fb fcav fbv; do
    sha256sum --quiet --check "runs/$bank$stage.sha256"
done
out="shards-$extra-$bank"
inputs=pxrd-challenge/inputs
fit="rm-$bank.jsonl"
picks="rm-$bank-final.jsonl"
baseline="sites-$bank.jsonl"
tag="$bank$extra"
case "$mode" in
    raw) family=shards ;;
    aligned)
        case "$extra" in
            mc3d) method=mcell ;;
            viva_aflow) method=vcell ;;
            *) exit 2 ;;
        esac
        sha256sum --check --quiet "runs/$tag.sha256"
        sha256sum --check --quiet "$out/frozen.sha256"
        baseline="$out/final.jsonl"
        out="aligned-$extra-$bank"
        tag="${bank}$method"
        family=shard_metric ;;
    *) exit 2;;
esac
mkdir "$out"
for source in "${sources[@]}"; do
    sha256sum "$source.db" "$source.lines" >>"$out/sources.sha256"
done
python -W ignore -m pxrd.prototypes.complete "$inputs" "$fit" "$picks" "$out/raw.jsonl" \
    --workers "$workers" --preserve "$baseline" --family "$family" --shards "${sources[@]}"
python -W ignore -m pxrd.prototypes.confirm "$inputs" "$fit" "$out/raw.jsonl" \
    "$out/final.jsonl" --primary "$baseline"
sha256sum --quiet --check "$out/sources.sha256"
sha256sum "$out/sources.sha256" "$fit" "$picks" "$baseline" "$out/"*.jsonl > "$out/frozen.sha256"
sha256sum --quiet --check "$out/frozen.sha256"
python -W ignore -m pxrd.prototypes.freeze "$out/final.jsonl" --tag "$tag" \
    --fallback "f-$bank.jsonl" "balance-$bank.jsonl" --method balanced
sha256sum --quiet --check "runs/$tag.sha256"
sha256sum "runs/$tag.sha256"
