#!/usr/bin/env bash
# Exploratory J VARIANTS forecast. The eight primary arms and REINDEX are fixed.
set -euo pipefail
root=$(realpath "${1:?experiment path}")
draw=${2:?registered draw digest}
primary=${3:?registered primary prediction digest}
extra=${4:?registered REINDEX prediction digest}
workers=${5:-1}
repo=$(cd "$(dirname "$0")/.." && pwd)
[[ $# -le 5 && "$workers" =~ ^[1-9][0-9]*$ ]] || exit 2
for sum in "$draw" "$primary" "$extra"; do [[ "$sum" =~ ^[a-f0-9]{64}$ ]] || exit 2; done
cd "$root/novelty"
for entry in score.json reindex-score.json variants-score.json variants.json \
    j/pxrd-challenge/reference j/variants-j j/runs/jvariants{,.sha256}; do
    [[ ! -e "$entry" && ! -L "$entry" ]] || exit 2
done
printf '%s  %s\n' "$draw" draw.sha256 "$primary" frozen.json "$extra" reindex.json |
    sha256sum --check --quiet -
inputs=$(grep -E '^[a-f0-9]{64}  inputs/(samples[.]json|profiles[.]npz)$' draw.sha256)
[[ $(wc -l <<<"$inputs") -eq 2 ]] || exit 2
sha256sum --check --quiet - <<<"$inputs"
[[ $(realpath j/pxrd-challenge/inputs) == "$PWD/inputs" ]] || exit 2
cmp j/guard/sitecustomize.py "$repo/scripts/replay_observer.py"
python - "$draw" "$primary" "$extra" <<'PY'
import sys
from pathlib import Path
from pxrd.refit.novelty_variants import check_prior
check_prior(Path.cwd(), *sys.argv[1:])
PY
sha256sum --check --quiet "$repo/docs/reindex-inputs.sha256"
cp -n "$root/precision/variants.json" precision/
printf '%s  %s\n' 55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3 \
    precision/variants.json | sha256sum --check --quiet -
native=$(python -c 'import pathlib, pxrd_rings; print(pathlib.Path(pxrd_rings.__file__).resolve().parent)')
work=$(python -c 'import sys; print(sys.prefix)')
cd j
export PXRD_AUDIT_SCOPE="$root" PXRD_MAP_PARTS=1
export PXRD_AUDIT_ALLOW="$PWD:$root/novelty/inputs:$root/novelty/precision:$native:$work"
export PYTHONPATH="$PWD/guard:$native:$repo" PYTHONSAFEPATH=1 PYTHONDONTWRITEBYTECODE=1
bash "$repo/scripts/joint_study.sh" predict j "$workers" variants
