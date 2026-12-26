#!/usr/bin/env bash
# From a single public catalogue archive and two observation files to seven ZIPs.
# Run under the refit Python environment, with rebuilt native modules on PYTHONPATH.
set -euo pipefail
umask 077
repo=$(cd "$(dirname "$0")/.." && pwd -P)
[[ $# == 4 && "$4" =~ ^[1-9][0-9]*$ && -n "${PYTHONPATH:-}" ]] || exit 2
archive=$(realpath -e -- "$1")
inputs=$(realpath -e -- "$2")
dest=$(realpath -ms -- "$3")
[[ ! -e "$dest" && ! -L "$dest" ]] || exit 2
check() {
    [[ $(sha256sum <"$1" | cut -c1-64) == "$2" ]] || {
        echo "Unexpected SHA-256 for $1" >&2; exit 2
    }
}
samples=b47407f23fa5d0f13e8f3119dd2ab962cad049d12dae739331de168a4d066af7
profiles=087821c0038a6fcde1d460bf52a68546b491a44d60423cbfdaf1825bac27bb09
check "$inputs/samples.json" "$samples"
check "$inputs/profiles.npz" "$profiles"
check "$archive" 18cf2dcd08e283fa8878bf0bff391cd2f0f637cb9b385cba5038ae7ab51d35d6
mkdir -- "$dest"
cd "$dest"
dest=$PWD
mkdir bank guard cache
mkdir -p bank/pxrd-challenge/inputs
cp -- "$inputs"/{samples.json,profiles.npz} bank/pxrd-challenge/inputs/
cp -- "$repo/scripts/replay_observer.py" guard/sitecustomize.py
tar --zstd -xkf "$archive" -C bank
cd bank
check pxrd-challenge/inputs/samples.json "$samples"
check pxrd-challenge/inputs/profiles.npz "$profiles"
check union.sha256 992489861ce44debd22ebd44f988f2e8fcc90a7a6d74db621d73c9844a4c8e2a
sha256sum --check --quiet union.sha256
export JOBS="$4" PYTHONSAFEPATH=1 PYTHONDONTWRITEBYTECODE=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export XDG_CACHE_HOME="$dest/cache" MPLCONFIGDIR="$dest/cache"
export PXRD_AUDIT_SCOPE="$dest" PXRD_AUDIT_ALLOW="$dest/bank:$dest/cache:$dest/guard"
export PYTHONPATH="$dest/guard:$PYTHONPATH"
run() {
    local logfile="$dest/$1.log"
    shift
    "$@" 2>&1 | tee "$logfile"
    grep -q '^PXRD_AUDIT_ACTIVE ' "$logfile"
    if grep -Eq '^PXRD_AUDIT_(CONFIGURATION_ERROR|DENIED)' "$logfile"; then exit 2; fi
}
run predict bash "$repo/scripts/paired_predict.sh" python
check rank_train.json 8f23ca37dd2d336e2bdc61d461b709067cb1371ee51f6298f9794a189df853ec
check runs/frozen.sha256 0b51a105303f2de0d207a9548187c7b175af2e3f6f23b4914cbcaeb06177058c
sha256sum --check --quiet runs/frozen.sha256
run records python -m pxrd.refit.retry_records .
run archive python -m pxrd.refit.retry_pack pxrd-retry-submissions.zip
check pxrd-retry-submissions.zip 36396cb023208a831ac7922da785abb04de5d2bbf43ec7a3cd67e1aa373544ad
sha256sum union.sha256 pxrd-challenge/inputs/{samples.json,profiles.npz} beam.jsonl \
    count_probs.json stage_fits.json rank_train.json paired.jsonl runs/frozen.sha256 \
    pxrd-retry-submissions.zip > replay.sha256
sha256sum --check --quiet replay.sha256
sha256sum replay.sha256
