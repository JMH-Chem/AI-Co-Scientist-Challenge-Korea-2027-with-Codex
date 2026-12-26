#!/usr/bin/env bash
# Blind public RM and EXTRA run. The panel key and prior predictions stay outside.
set -euo pipefail
umask 077
repo=$(cd "$(dirname "$0")/.." && pwd -P)
root=$(realpath -e -- "${1:?root with original catalogue and extra-trial}")
pin=${2:?registered digest of draw.sha256}
jobs=${3:-1}
trial="$root/extra-trial"
dest="$trial/inference"
[[ "$jobs" =~ ^[1-9][0-9]*$ && "$pin" =~ ^[a-f0-9]{64}$ ]] || exit 2
[[ ! -e "$dest" && ! -L "$dest" ]] || exit 2
printf '%s  %s\n' "$pin" "$trial/draw.sha256" | sha256sum --quiet --check -
native=$(python -c 'from pathlib import Path; import pxrd_cpu;print(Path(pxrd_cpu.__file__).resolve().parent)')
work=$(python -c 'import sys;print(sys.prefix)')
mkdir "$dest"
cd "$dest"
mkdir guard cache
cp "$repo/scripts/replay_observer.py" guard/sitecustomize.py
for item in expanded.db spans.bin sparse.bin chemistry.json source_stats.json union.sha256; do
    ln -- "$(realpath -e -- "$root/$item")" .
done
for item in train1.jsonl train-missing.jsonl split/train.json; do
    ln -- "$(realpath -e -- "$root/precision/$item")" .
done
ln -- "$trial/draw.sha256" .
ln -s -- "$trial/inputs" .
sha256sum --check --quiet - <<'SHA'
992489861ce44debd22ebd44f988f2e8fcc90a7a6d74db621d73c9844a4c8e2a  union.sha256
58ecce5491bc763c5bcde042f993a59a989113e63215769f7ef5b3822cbcc2ff  train1.jsonl
22a852f723ba8fe37e4ec93aebe425925ec403b11dd1b66220c8ae5603650a7d  train-missing.jsonl
0f13008ba73a0c885d4fa4f99eff6b8094d7fac213ea4c77c0a134511fbb6b93  train.json
SHA
sha256sum --check --quiet union.sha256
export PXRD_AUDIT_SCOPE="$root" PXRD_AUDIT_ALLOW="$dest:$native:$work:$trial/inputs"
export PYTHONPATH="$PWD/guard:$native:$repo" PYTHONSAFEPATH=1 PYTHONDONTWRITEBYTECODE=1
export XDG_CACHE_HOME="$PWD/cache" MPLCONFIGDIR="$PWD/cache"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
{
    python - "$pin" <<'PY'
from pathlib import Path
from sys import argv
from pxrd.search.feature_draw import verify_draw
verify_draw(Path("."), argv[1])
PY
    python -W ignore -m pxrd.refit.run inputs initial.jsonl --retain --workers "$jobs"
    python -W ignore -m pxrd.refit.spectral inputs initial.jsonl spectral.jsonl --workers "$jobs"
    python -W ignore -m pxrd.refit.rescue inputs spectral.jsonl sr.jsonl --workers "$jobs"
    python -W ignore -m pxrd.refit.elastic inputs sr.jsonl rm.jsonl --cap 5 --workers "$jobs"
    python -W ignore -m pxrd.refit.select train1.jsonl train.json rm.jsonl rm-pred.jsonl
    python -W ignore -m pxrd.refit.robust train1.jsonl train-missing.jsonl train.json \
        --predict rm.jsonl rm-pred.probs rm-final.jsonl
    python -W ignore -m pxrd.refit.extra inputs rm.jsonl rm-final.jsonl addition.jsonl \
        --public --workers "$jobs"
} 2>&1 | tee predict.log
[[ "$(grep -c PXRD_AUDIT_ACTIVE predict.log)" -ge 8 ]] || exit 2
if grep -Eq 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' predict.log; then exit 2; fi
sha256sum draw.sha256 union.sha256 train1.jsonl train-missing.jsonl train.json \
    rm.jsonl rm-final.jsonl addition.jsonl predict.log >frozen.sha256
sha256sum --check --quiet frozen.sha256
sha256sum frozen.sha256
