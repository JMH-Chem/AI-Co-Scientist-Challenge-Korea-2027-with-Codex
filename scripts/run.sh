#!/usr/bin/env bash
# Run from the working directory populated by setup.sh.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
export PYTHONPATH="$repo"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export MPLCONFIGDIR="$PWD/cache" XDG_CACHE_HOME="$PWD/cache"
export JOBS=${JOBS:-6}
ulimit -s 65536
infer() { work/bin/python -m "pxrd.$1" "${@:2}"; }
score() {
    (cd pxrd-challenge && ../venv/bin/python -m score_submission "../runs/$1") > "$1-results.json"
}
(cd pxrd-challenge && sha256sum -c --quiet SHA256SUMS-val)
infer library
infer select pursuit
score pursuit
infer xdec
for method in xdec xdec05; do
    infer select "$method"
    score "$method"
done
infer phase
infer select phase
score phase
[[ -f guided.pt ]] || infer guidance
[[ -f gate.pt ]] || infer confidence
infer combined
infer select combined
score combined
infer refine
score dara
venv/bin/python -m pxrd.report
venv/bin/python -m pxrd.coverage > coverage.json
venv/bin/python -m pxrd.partial > partial.json
