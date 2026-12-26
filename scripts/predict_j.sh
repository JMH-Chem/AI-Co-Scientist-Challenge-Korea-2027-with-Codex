#!/usr/bin/env bash
# Predict on a new observation-only input folder. No scoring or prior predictions.
set -euo pipefail
umask 077
[[ $# == 6 && "$5" =~ ^[1-9][0-9]*$ && "$6" =~ ^(bands|routed)$ ]] || {
    echo "Usage: predict_j.sh BANK SOURCES INPUTS NEW_DIRECTORY WORKERS bands|routed" >&2
    exit 2
}
repo=$(cd "$(dirname "$0")/.." && pwd -P)
bank=$(realpath -e -- "$1")
public=$(realpath -e -- "$2")
observed=$(realpath -e -- "$3")
jobs=$5
arm=$6
for f in samples.json profiles.npz; do
    [[ -s "$observed/$f" && -f "$observed/$f" && ! -L "$observed/$f" ]] || exit 2
done
mkdir -- "$4"
cd -- "$4"
trial=$(pwd -P)
mkdir inputs
cp -- "$observed"/{samples.json,profiles.npz} inputs/
sha256sum inputs/{samples.json,profiles.npz} >forward.sha256
(cd "$observed"; sha256sum samples.json profiles.npz) | sed 's/  /  inputs\//' | cmp - forward.sha256
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
export PYTHONSAFEPATH=1 PYTHONDONTWRITEBYTECODE=1 PXRD_MAP_PARTS=1
python -m pxrd.refit.forward inputs
# The public bank and training data are immutable, linked on one filesystem.
echo "4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb  union.sha256" |
    (cd "$bank" && sha256sum --quiet --check -)
bash "$repo/scripts/transfer_bank.sh" "$bank" . j
bash "$repo/scripts/holdout_sources.sh" "$public" .
sha256sum --check --quiet "$repo/docs/reindex-inputs.sha256"
sha256sum --check --quiet - <<'SHA'
55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3  precision/variants.json
ba8c1f96d41fce5b82bf70ecb5e286fe719cf9cd079842c0b9aa34067b70f6bf  precision/wyckoff.json
SHA
if [[ "$arm" == routed ]]; then
    for lib in mono symprec; do
        file="precision/$lib.json"
        [[ -f "$public/$file" && ! -L "$public/$file" ]] || exit 2
        ln -- "$public/$file" "$file"
    done
    sha256sum --check --quiet - <<'SHA'
078c20417f5466c483f03bb987858423379db2bfd8f43b30694c35dce6becf46  precision/mono.json
c0fe81199537d2d2c6bbaa818ea4ebc22f9287dc042f545b1f8dfdc3f5f89302  precision/symprec.json
SHA
fi
sha256sum j/union.sha256 additions.sha256 j-additions.sha256 precision/*.json precision/donor-mask.bin >>forward.sha256
sha256sum --quiet --check forward.sha256
mkdir j/guard j/cache
cp -- "$repo/scripts/replay_observer.py" j/guard/sitecustomize.py
native=$(python -c 'from pathlib import Path; import pxrd_cpu,pxrd_rings;print(Path(pxrd_cpu.__file__).resolve().parent)')
venv=$(python -c 'import sys;print(sys.prefix)')
cd j
# Monitor earlier trials in the same working tree and reject any reference path.
scope=$(python - "$trial" "$public" "$bank" <<'PY'
import os
import sys

root = os.path.commonpath(sys.argv[1:])
print(os.path.dirname(sys.argv[1]) if root == "/" else root)
PY
)
export PXRD_AUDIT_SCOPE="$scope"
export PXRD_AUDIT_ALLOW="$PWD:$trial/inputs:$trial/precision:$native:$venv:$repo/pxrd:$repo/scripts"
export PYTHONPATH="$PWD/guard:$native:$repo"
export XDG_CACHE_HOME="$PWD/cache" MPLCONFIGDIR="$PWD/cache"
combine() {
    sha256sum "$2-j/frozen.sha256" "$3-j/frozen.sha256" >"../forward-$1.sha256"
    bash "$repo/scripts/ensemble_study.sh" forward j "$jobs" "$1"
}
{
    bash "$repo/scripts/replay_window.sh" "$trial" ../inputs j ../precision/donor-mask.bin "$jobs"
    bash "$repo/scripts/pool_study.sh" predict j "$jobs" prepare
    bash "$repo/scripts/pool_study.sh" predict j "$jobs" protect
    bash "$repo/scripts/reconsider_study.sh" predict j "$jobs"
    for method in reindex variants bands; do
        bash "$repo/scripts/joint_study.sh" predict j "$jobs" "$method"
    done
    python -m pxrd.refit.bundle runs/jbands runs/jbands.sha256 jbands.zip
    if [[ "$arm" == routed ]]; then
        for method in replace tilt fine symprec; do
            bash "$repo/scripts/joint_study.sh" predict j "$jobs" "$method"
        done
        combine ensemble replace tilt
        combine branches fine ensemble
        combine routed branches symprec
        python -m pxrd.refit.bundle runs/jrouted runs/jrouted.sha256 jrouted.zip
    fi
} >../predict.log 2>&1
grep -q PXRD_AUDIT_ACTIVE ../predict.log
if grep -Eq 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' ../predict.log; then exit 2; fi
[[ "$(realpath -e pxrd-challenge/inputs)" == "$trial/inputs" ]] || exit 2
sha256sum --quiet --check runs/jbands.sha256 "runs/j$arm.sha256"
cd ..
sha256sum --quiet --check forward.sha256
sha256sum forward*.sha256 predict.log j/runs/jbands.sha256 j/jbands.zip >export.sha256
if [[ "$arm" == routed ]]; then sha256sum j/runs/jrouted.sha256 j/jrouted.zip >>export.sha256; fi
sha256sum --quiet --check export.sha256
sha256sum export.sha256 "j/j$arm.zip"
