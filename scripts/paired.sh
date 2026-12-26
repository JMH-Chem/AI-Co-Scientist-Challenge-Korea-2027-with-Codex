#!/usr/bin/env bash
# Run in a clean working directory with the rebuilt DB, indices and original package.
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
export PYTHONPATH="$repo:$PWD" OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export JOBS=${JOBS:-4}
export XDG_CACHE_HOME="$PWD/cache" MPLCONFIGDIR="$PWD/cache"
printf '%s  %s\n' fd340ff524320a5d2e6aad587dec7a0e18d43f39e3e71bb3224dfcee6e371d3f pxrd-challenge/SHA256SUMS-val | sha256sum -c -
(cd pxrd-challenge && sha256sum -c --quiet SHA256SUMS-val)
bash "$repo/scripts/paired_predict.sh" work/bin/python
methods=(pursuit beam auto physics retry_b40 retry_b80 retry_d40 retry_d80 retry_u80 retry_w80)
score() {
    local name=$1
    venv/bin/python pxrd-challenge/score_submission.py "$PWD/runs/$name" > "$name-results.json"
}
pids=()
for method in "${methods[@]}"; do
    score "$method" &
    pids+=("$!")
    if (( ${#pids[@]} >= JOBS )); then
        wait "${pids[0]}"
        pids=("${pids[@]:1}")
    fi
done
for pid in "${pids[@]}"; do wait "$pid"; done
sha256sum --quiet -c runs/frozen.sha256
work/bin/python -m pxrd.search.paired_audit --workers "$JOBS" > paired_summary.json
