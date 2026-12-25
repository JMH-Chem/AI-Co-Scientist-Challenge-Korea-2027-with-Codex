#!/usr/bin/env bash
# Create a separate inference work area with only public data and unlabeled inputs.
set -euo pipefail
umask 077
repo=$(cd "$(dirname "$0")/.." && pwd -P)
root=$(realpath -e -- "${1:?experiment root with the base bank and feature-trial}")
pin=${2:?registered digest for draw.sha256}
workers=${3:-1}
trial="$root/feature-trial"
dest="$trial/inference"
[[ "$workers" =~ ^[1-9][0-9]*$ && "$pin" =~ ^[a-f0-9]{64}$ ]] || exit 2
[[ ! -e "$dest" && ! -L "$dest" ]] || exit 2
printf '%s  %s\n' "$pin" "$trial/draw.sha256" | sha256sum --quiet --check -
native=$(python -c 'from pathlib import Path; import pxrd_cpu;print(Path(pxrd_cpu.__file__).resolve().parent)')
work=$(python -c 'import sys;print(sys.prefix)')
mkdir "$dest"
cd "$dest"
mkdir guard cache panel
cp "$repo/scripts/replay_observer.py" guard/sitecustomize.py
for item in expanded.db spans.bin sparse.bin chemistry.json source_stats.json union.sha256 rank_train.json; do
    ln -- "$(realpath -e -- "$root/$item")" .
done
ln -- "$trial/draw.sha256" panel/
ln -s -- "$trial/inputs" panel/
export PXRD_AUDIT_SCOPE="$root" PXRD_AUDIT_ALLOW="$dest:$native:$work:$trial/inputs"
export PYTHONPATH="$PWD/guard:$native:$repo" PYTHONSAFEPATH=1 PYTHONDONTWRITEBYTECODE=1
export XDG_CACHE_HOME="$PWD/cache" MPLCONFIGDIR="$PWD/cache"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
python -W ignore -m pxrd.search.feature_predict panel "$pin" --workers "$workers" 2>&1 | tee predict.log
grep -q PXRD_AUDIT_ACTIVE predict.log
if grep -Eq 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' predict.log; then exit 2; fi
sha256sum panel/shortlists.jsonl.gz
