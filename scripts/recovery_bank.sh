#!/usr/bin/env bash
# Build a new, prefix-preserving directory. This is a fresh reproduction with
# the original 3,983,209 and 4,294,225 row directories already in place.
set -euo pipefail
old=$(realpath "${1:?AFLOW-1 directory}")
train=$(realpath "${2:?synthetic training directory}")
out=${3:?new output directory}
workers=${4:-2}
root=$PWD
test ! -e "$out"
test ! -e "$out.partial"
test -s "$old/af1.jsonl"
test -s "$old/af1-pred.jsonl"
test -s "$train/lattice.txt"
export PYTHONPATH="$root:$old:$train:${PYTHONPATH:-}"
(cd "$old" && sha256sum --check --quiet runs/af1.sha256)
python -m pxrd.expand.integrity "$old" --base .
python -m pxrd.expand.nomad nomad/meta
read -r pages total < <(python - <<'PY'
from pathlib import Path
from pxrd.expand.nomad import read
root = Path("nomad/meta")
n = read(root / "meta-00000.json.gz")["pagination"]["total"]
print((n+4999)//5000, n)
PY
)
if [[ "$pages" != 1358 || "$total" != 6788692 ]]; then
    echo "NOMAD snapshot size changed. Use an independently versioned output." >&2
    exit 2
fi
parts=()
for (( i=0; i<pages; i+=100 )); do
    j=$(( i + 100 ))
    if (( j > pages )); then j=$pages; fi
    printf -v part 'nomad/p%04d' "$i"
    python -m pxrd.lattice.public nomad/meta "$part" "$i" "$j"
    (
        cd "$old"
        python -m pxrd.lattice.screen "$train/lattice.txt" af1.jsonl "$root/$part" \
            --predictions af1-pred.jsonl --workers "$workers"
    )
    parts+=("$part")
done
config=(nomad/coords "${parts[@]}" --profiles "$old/af1.jsonl" "$old/af1-pred.jsonl" \
    --combined --limit 160 --narrow 10)
python -m pxrd.lattice.acquire "${config[@]}" --batch 160
python -m pxrd.lattice.acquire "${config[@]}" --stage nomad_final
python -m pxrd.expand.import_db alex_ps alex_scan mp26c
shards=(nomad_final alex_ps alex_scan mp26c)
python -m pxrd.expand.precompute --workers "$workers" "${shards[@]}"
python -m pxrd.expand.append "$out" "${shards[@]}" --base "$old"
python -m pxrd.expand.integrity "$out" --base "$old"
