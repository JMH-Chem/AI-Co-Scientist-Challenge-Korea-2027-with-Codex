#!/usr/bin/env bash
# Independent, later public catalogue search on frozen synthetic estimates.
set -euo pipefail
part=${1:?tune or test}
bank=${2:?full or cross}
extra=${3:?aflow1, layers, gnome, mc3d, mp25c, mp_relax, nomad_extra, nomad_oqmd, nomad_mp, lemat_oqmd, viva_aflow, vnomad or vcollections}
workers=${4:-1}
mode=${5:-raw}
case "$part" in tune|test) ;; *) exit 2;; esac
case "$bank" in
    full)
        inputs="split/$part"
        fit="$part-metric-full.jsonl"
        baseline="m-$part/full.jsonl"
        scoring=.;;
    cross)
        inputs="../afdb/cross/$part"
        fit="cross-$part-scale.jsonl"
        baseline="cross-$part-q.jsonl"
        scoring=../afdb;;
    *) exit 2;;
esac
case "$extra" in
    stress) sources=(../staging/stress_aflow1) ;;
    aflow1) sources=(../staging/aflow1) ;;
    mc3d) sources=(../staging/mc3d_pbe_v1 ../staging/mc3d_pbesol_v1 ../staging/mc3d_pbesol_v2) ;;
    mp25c|mp_relax|nomad_extra|nomad_oqmd|nomad_mp|lemat_oqmd|viva_aflow|vnomad|vcollections) sources=("../staging/$extra") ;;
    gnome) sources=(../staging/gnome) ;;
    layers) sources=(../staging/alex_1d ../staging/alex_2d) ;;
    *) exit 2;;
esac
previous="sites-$part-$bank.jsonl"
out="shards-$extra-$part-$bank"
case "$mode" in
    raw) family=shards ;;
    aligned)
        case "$extra" in stress|mc3d|viva_aflow) ;; *) exit 2;; esac
        sha256sum --check --quiet "$out/frozen.sha256"
        previous="$out/final.jsonl"
        family=shard_metric
        out="aligned-$extra-$part-$bank" ;;
    *) exit 2;;
esac
mkdir "$out"
for source in "${sources[@]}"; do
    sha256sum "$source.db" "$source.lines" >>"$out/sources.sha256"
done
python -W ignore -m pxrd.prototypes.complete "$inputs" "$fit" "$baseline" "$out/raw.jsonl" \
    --workers "$workers" --preserve "$previous" --family "$family" --shards "${sources[@]}"
python -W ignore -m pxrd.prototypes.confirm "$inputs" "$fit" "$out/raw.jsonl" \
    "$out/final.jsonl" --primary "$previous"
sha256sum --check --quiet "$out/sources.sha256"
sha256sum "$out/sources.sha256" "$fit" "$baseline" "$previous" "$out/"*.jsonl > "$out/frozen.sha256"
sha256sum --check --quiet "$out/frozen.sha256"
manifest=$(realpath "$inputs.json")
proposals="$PWD/$out/final.jsonl"
# The positive control explicitly provides the secondary public source to
# the final retrieval step. This is not a source-omission benchmark.
(
    cd "$scoring"
    python -W ignore -m pxrd.prototypes.check "$manifest" "$proposals" \
        --shift none --workers "$workers"
) > "$out/summary.json"
