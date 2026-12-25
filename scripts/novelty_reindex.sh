#!/usr/bin/env bash
# Additional synthetic comparison after the eight main predictions are frozen.
set -euo pipefail
root=$(realpath "${1:?experiment path}")
draw=${2:?registered draw digest}
primary=${3:?registered primary prediction digest}
workers=${4:-1}
repo=$(cd "$(dirname "$0")/.." && pwd)
[[ "$workers" =~ ^[1-9][0-9]*$ && "$draw" =~ ^[a-f0-9]{64}$ && "$primary" =~ ^[a-f0-9]{64}$ ]] || exit 2
cd "$root/novelty"
for entry in score.json reindex.json j/pxrd-challenge/reference j/reindex-j j/runs/jreindex{,.sha256}; do
    [[ ! -e "$entry" && ! -L "$entry" ]] || exit 2
done
printf '%s  %s\n' "$draw" draw.sha256 "$primary" frozen.json | sha256sum --check --quiet -
inputs=$(grep -E '^[a-f0-9]{64}  inputs/(samples[.]json|profiles[.]npz)$' draw.sha256)
[[ $(wc -l <<<"$inputs") -eq 2 ]] || exit 2
sha256sum --check --quiet - <<<"$inputs"
[[ $(realpath j/pxrd-challenge/inputs) == "$PWD/inputs" ]] || exit 2
cmp j/guard/sitecustomize.py "$repo/scripts/replay_observer.py"
python - <<'PY'
import json
from pathlib import Path
from pxrd.refit import novelty
if json.loads(Path("frozen.json").read_bytes()) != novelty.registered(Path.cwd()):
    raise ValueError("primary exports changed")
PY
(cd .. && sha256sum --check --quiet "$repo/docs/reindex-inputs.sha256")
cp -n "$root"/precision/{alex,ordered,axis-templates}.json precision/
sha256sum --check --quiet "$repo/docs/reindex-inputs.sha256"
native=$(python -c 'import pathlib, pxrd_rings; print(pathlib.Path(pxrd_rings.__file__).resolve().parent)')
work=$(python -c 'import sys; print(sys.prefix)')
cd j
export PXRD_AUDIT_SCOPE="$root" PXRD_MAP_PARTS=1
export PXRD_AUDIT_ALLOW="$PWD:$root/novelty/inputs:$root/novelty/precision:$native:$work"
export PYTHONPATH="$PWD/guard:$native:$repo" PYTHONSAFEPATH=1 PYTHONDONTWRITEBYTECODE=1
bash "$repo/scripts/joint_study.sh" predict j "$workers" reindex
