#!/usr/bin/env bash
# Usage: in a clean directory, bash "$repo/scripts/expand.sh" /path/to/completed/MP500/workdir
set -euo pipefail
repo=$(cd "$(dirname "$0")/.." && pwd)
base=$(cd "${1:?path to the previous run}" && pwd)
export PYTHONPATH="$repo"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$PWD/cache" XDG_CACHE_HOME="$PWD/cache"
if [[ "$base" == "$PWD" ]]; then
    echo 'Use a separate directory so that the previous experiment stays unchanged' >&2
    exit 1
fi
for item in pxrd-challenge PhaseDifformer MP500.db venv work xdec.npz phase.npz phase.pt guided.pt gate.pt; do
    test -e "$base/$item"
    [[ -e "$item" ]] || ln -s "$base/$item" .
    [[ "$item" -ef "$base/$item" ]]
done
(cd pxrd-challenge && sha256sum -c --quiet SHA256SUMS-val)
uv pip install --python work/bin/python 'h5py==3.16.0' 'ijson==3.6.0'
bash "$repo/scripts/build_cpu.sh"
if [[ ! -f expanded.db ]]; then
    work/bin/python -m pxrd.expand.download
    work/bin/python -m pxrd.expand.import_db
    work/bin/python -m pxrd.expand.precompute --workers "${JOBS:-3}"
    work/bin/python -m pxrd.expand.supplement "${JOBS:-3}"
    work/bin/python -m pxrd.expand.merge
fi
work/bin/python -m unittest discover -s "$repo/tests"
bash "$repo/scripts/evaluate_union.sh" "$base"
