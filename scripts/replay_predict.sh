#!/usr/bin/env bash
# End-to-end prediction from a clean working catalogue. No reference argument.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
data=$(realpath "${1:?directory with staging/ and precision/}")
inputs=$(realpath "${2:?PXRD inputs directory}")
tag=${3:?af, n, extended, j, k, l or x}
until_arm=${4:-fca}
workers=${5:-2}
training=$data/precision
case "$tag" in af|n|extended|j|k|l|x) ;; *) exit 2;; esac
case "$until_arm" in fca|fcat|fcav) ;; *) exit 2;; esac
test -s "$inputs/profiles.npz" && test -s "$inputs/samples.json" || exit 2
test ! -e runs && test ! -e pxrd-challenge || exit 2
sha256sum --quiet --check union.sha256
(cd "$data" && sha256sum --quiet --check additions.sha256)
if [[ "$tag" == j || "$tag" == l || "$tag" == x ]]; then (cd "$data" && sha256sum --quiet --check j-additions.sha256); fi
if [[ "$tag" == k || "$tag" == l || "$tag" == x ]]; then (cd "$data" && sha256sum --quiet --check k-additions.sha256); fi
if [[ "$tag" == x ]]; then (cd "$data" && sha256sum --quiet --check x-additions.sha256); fi
python - "$tag" "$data" <<'PY'
import json,sys
from pathlib import Path
order = ["aflow1","nomad_final","alex_ps","alex_scan","mp26c","oqmd21","jarvis25","cod_exp",
         "nomad_stages", "nomad_xml", "nomad_second"]
tag = sys.argv[1]
if tag in ("k", "l", "x"):
    order.insert(5, "viva_aflow")
if tag == "x":
    from pxrd.expand.xbank import sources
    order.extend(sources(Path(sys.argv[2])))
n = {"af":1, "n":5, "extended":8, "j":11, "k":6, "l":12, "x":len(order)}[tag]
expected = order[:n]
sources = list(json.loads(Path("source_stats.json").read_bytes()))
if sources[-n:] != expected or any(label in sources[:-n] for label in order + ["viva_aflow"]):
    raise ValueError("wrong public catalogue for this tag")
PY
mkdir pxrd-challenge
ln -s "$inputs" pxrd-challenge/inputs
if [[ "$tag" == af ]]; then
    python -m pxrd.refit.run pxrd-challenge/inputs af1.jsonl --retain --workers "$workers"
    python -m pxrd.refit.select "$training/train1.jsonl" "$training/split/train.json" af1.jsonl af1-pred.jsonl
    python -m pxrd.refit.freeze af1.jsonl af1-pred.jsonl af1
    python -m pxrd.refit.rescue pxrd-challenge/inputs af1.jsonl scale-af.jsonl --workers "$workers"
    python -m pxrd.refit.spectral pxrd-challenge/inputs af1.jsonl spectral-af.jsonl --workers "$workers"
    python -m pxrd.refit.rescue pxrd-challenge/inputs spectral-af.jsonl sr-af.jsonl --workers "$workers"
    for stem in scale spectral sr; do
        python -m pxrd.refit.select "$training/train1.jsonl" "$training/split/train.json" \
            "$stem-af.jsonl" "$stem-af-pred.jsonl"
    done
    bash "$root/recovery_freeze.sh" "$training" af
    bash "$root/recovery_direction.sh" "$training" af "$workers"
else
    bash "$root/recovery_predict.sh" "$training" "$tag" "$workers"
fi
bash "$root/recovery_index.sh" "$tag" "$workers"
bash "$root/extension_index.sh" "$tag" axial "$workers"
if [[ "$until_arm" != fca ]]; then
    bash "$root/extension_index.sh" "$tag" confirmed "$workers" "$training/donor75.json"
fi
if [[ "$until_arm" == fcav ]]; then
    bash "$root/extension_index.sh" "$tag" refined "$workers"
fi
for file in runs/*.sha256; do
    sha256sum --quiet --check "$file"
    sha256sum "$file"
done
