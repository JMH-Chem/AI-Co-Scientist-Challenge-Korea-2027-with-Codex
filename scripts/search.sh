#!/usr/bin/env bash
# Run from a fresh directory, with a completed expanded-DB workspace as argument.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
base=$(cd "${1:?path to expanded database run}" && pwd)
export PYTHONPATH="$repo" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export XDG_CACHE_HOME="$PWD/cache" MPLCONFIGDIR="$PWD/cache"
export JOBS=${JOBS:-4}
[[ "$base" != "$PWD" ]]
for item in work venv PhaseDifformer pxrd-challenge expanded.db sparse.bin spans.bin chemistry.json runs/pursuit; do
    test -e "$base/$item"
    mkdir -p "$(dirname "$item")"
    [[ -e "$item" ]] || ln -s "$base/$item" "$item"
    [[ "$item" -ef "$base/$item" ]]
done
(cd pxrd-challenge && sha256sum -c --quiet SHA256SUMS-val)
bash "$repo/scripts/build_cpu.sh"
work/bin/python -m unittest discover -s "$repo/tests"
score() {
    venv/bin/python pxrd-challenge/score_submission.py "$PWD/runs/$1" > "$1-results.json"
}
score pursuit
work/bin/python -m pxrd.search.beam
work/bin/python -m pxrd.search.stages
score beam
work/bin/python -m pxrd.search.count --simulate
score auto
work/bin/python -m pxrd.search.physics
score physics
venv/bin/python -m pxrd.partial pursuit beam auto physics >stage_partial.json
venv/bin/python -m pxrd.search.audit >beam_coverage.json
venv/bin/python -m pxrd.search.compare "$base"
