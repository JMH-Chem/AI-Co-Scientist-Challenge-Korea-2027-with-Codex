#!/usr/bin/env bash
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
base=$(cd "${1:?previous work directory}" && pwd)
export PYTHONPATH="$repo" OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1
export MPLCONFIGDIR="$PWD/cache" XDG_CACHE_HOME="$PWD/cache"
export JOBS=${JOBS:-4}
ulimit -s 65536
test -s expanded.db
test -s chemistry.json
test -s spans.bin
test -s sparse.bin
for method in pursuit xdec xdec05 phase combined dara; do
    if [[ "$method" == combined ]]; then
        work/bin/python -m pxrd.combined
    fi
    if [[ "$method" == dara ]]; then
        work/bin/python -m pxrd.refine
    else
        work/bin/python -m pxrd.select "$method"
    fi
    # The challenge directory can be a symlink to the previous run.
    venv/bin/python pxrd-challenge/score_submission.py "$PWD/runs/$method" > "$method-results.json"
done
venv/bin/python -m pxrd.expand.audit >coverage.json
venv/bin/python -m pxrd.expand.progressive
venv/bin/python -m pxrd.report
venv/bin/python -m pxrd.partial > partial.json
venv/bin/python -m pxrd.expand.compare "$base"
