#!/usr/bin/env bash
# Use the original A predictions and training-only public data. Compare controls later.
set -euo pipefail
umask 077
repo=$(cd "$(dirname "$0")/.." && pwd -P)
root=$(realpath -e -- "${1:?original experiment root}")
workers=${2:-1}
dest="$root/devfeatures"
[[ "$workers" =~ ^[1-9][0-9]*$ && ! -e "$dest" && ! -L "$dest" ]] || exit 2
native=$(python -c 'from pathlib import Path;import pxrd_cpu;print(Path(pxrd_cpu.__file__).resolve().parent)')
work=$(python -c 'import sys;print(sys.prefix)')
mkdir "$dest"
cd "$dest"
mkdir -p guard cache runs/{physics,pursuit,auto} pxrd-challenge/inputs
for item in expanded.db spans.bin sparse.bin chemistry.json source_stats.json union.sha256 \
    rank_train.json beam.jsonl count_probs.json runs/{physics,pursuit,auto}/predictions.json \
    pxrd-challenge/inputs/{samples.json,profiles.npz}; do
    ln -- "$(realpath -e -- "$root/$item")" "$item"
done
cat > inputs.sha256 <<'SHA'
992489861ce44debd22ebd44f988f2e8fcc90a7a6d74db621d73c9844a4c8e2a  union.sha256
8f23ca37dd2d336e2bdc61d461b709067cb1371ee51f6298f9794a189df853ec  rank_train.json
e933982adb3be8482a6af1380a6e79a2b0f6dc899ef61500e2157e4e2c2f8abc  beam.jsonl
16242a24c50d39b702b1d74389f2f986d224e1c00fa7c65cbf8ccd80178e2b94  count_probs.json
c3cf86c8534d58d71a6e67300fa1dc5ae39edf70168e6ba41ed7328858a41e22  runs/physics/predictions.json
37eef88ce8780ba30d58438acc832dd96874f8a286908d1167833f6b4fa0757b  runs/pursuit/predictions.json
f9f0bb2ebebd7c9e4829b0dc99fa9f05c21f0f3c5850a94b1c0d74aaa4b7c752  runs/auto/predictions.json
b47407f23fa5d0f13e8f3119dd2ab962cad049d12dae739331de168a4d066af7  pxrd-challenge/inputs/samples.json
087821c0038a6fcde1d460bf52a68546b491a44d60423cbfdaf1825bac27bb09  pxrd-challenge/inputs/profiles.npz
SHA
sha256sum --quiet --check inputs.sha256
sha256sum --quiet --check union.sha256
cp "$repo/scripts/replay_observer.py" guard/sitecustomize.py
export PXRD_AUDIT_SCOPE="$root" PXRD_AUDIT_ALLOW="$dest:$native:$work"
export PYTHONPATH="$dest/guard:$native:$repo" PYTHONSAFEPATH=1 PYTHONDONTWRITEBYTECODE=1
export XDG_CACHE_HOME="$PWD/cache" MPLCONFIGDIR="$PWD/cache"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 LC_ALL=C
python -W ignore -m pxrd.search.feature_development --workers "$workers" 2>&1 | tee predict.log
grep -q PXRD_AUDIT_ACTIVE predict.log
if grep -Eq 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' predict.log; then exit 2; fi
sha256sum --quiet --check inputs.sha256
for name in b40 c0 c40 d0 d40; do
    folder=runs/retry_$name
    sha256sum inputs.sha256 feature-paths.jsonl "$folder"/predictions.json \
        "$folder"/cifs/*.cif > "$folder.sha256"
    sha256sum --quiet --check "$folder.sha256"
done
sha256sum runs/retry_{b40,c0,c40,d0,d40}.sha256 > frozen.sha256
sha256sum frozen.sha256
