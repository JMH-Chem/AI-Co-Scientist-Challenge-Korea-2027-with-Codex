#!/usr/bin/env bash
# Replay the registered J methods on the new synthetic inputs, never their labels.
set -euo pipefail
umask 077
repo=$(cd "$(dirname "$0")/.." && pwd -P)
root=$(realpath -e -- "${1:?verified public bank directory}")
draw=${2:?registered holdout draw digest}
jobs=${3:-2}
phase=${4:-primary}
[[ "$jobs" =~ ^[1-9][0-9]*$ && "$draw" =~ ^[a-f0-9]{64}$ ]] || exit 2
panel=holdout
case "$phase" in
    primary|symprec) ;;
    oblique) panel=oblique; phase=primary ;;
    inclined) panel=oblique ;;
    counting|regimes) panel=$phase; phase=primary ;;
    counting-ensemble|counting-fine|counting-branches|regimes-ensemble|regimes-branches|regimes-routed)
        panel=${phase%%-*}; phase=${phase#*-} ;;
    *) exit 2 ;;
esac
cd "$root/$panel"
trial=$PWD
[[ ! -e score.json && ! -e frozen.json && ! -L frozen.json ]] || exit 2
printf '%s  draw.sha256\n' "$draw" | sha256sum --quiet --check -
inputs=$(grep -E '^[a-f0-9]{64}  inputs/(samples[.]json|profiles[.]npz)$' draw.sha256)
[[ $(wc -l <<<"$inputs") -eq 2 ]] || exit 2
sha256sum --quiet --check - <<<"$inputs"
if [[ "$phase" == primary ]]; then
    bash "$repo/scripts/transfer_bank.sh" "$root/jdb" . j
    bash "$repo/scripts/holdout_sources.sh" "$root" "$trial"
    mkdir j/guard
    cp "$repo/scripts/replay_observer.py" j/guard/sitecustomize.py
    if [[ "$panel" == oblique || "$panel" == counting || "$panel" == regimes ]]; then
        ln -- "$(realpath -e -- "$root/precision/mono.json")" precision/mono.json
    fi
    if [[ "$panel" == regimes ]]; then
        ln -- "$(realpath -e -- "$root/precision/symprec.json")" precision/symprec.json
    fi
else
    sha256sum --quiet --check primary.sha256
    if [[ "$panel" == regimes ]]; then
        if [[ "$phase" != ensemble ]]; then sha256sum --quiet --check ensemble.sha256; fi
        if [[ "$phase" == routed ]]; then sha256sum --quiet --check branches.sha256; fi
    elif [[ "$panel" == counting ]]; then
        if [[ "$phase" == branches ]]; then sha256sum --quiet --check ensemble.sha256 fine.sha256; fi
    else
        ln -- "$(realpath -e -- "$root/precision/$phase.json")" "precision/$phase.json"
    fi
fi
if [[ "$panel" == oblique || "$panel" == counting || "$panel" == regimes ]]; then
    echo "078c20417f5466c483f03bb987858423379db2bfd8f43b30694c35dce6becf46  precision/mono.json" | sha256sum --check --quiet -
fi
if [[ "$panel" == regimes ]]; then
    echo "c0fe81199537d2d2c6bbaa818ea4ebc22f9287dc042f545b1f8dfdc3f5f89302  precision/symprec.json" | sha256sum --check --quiet -
fi
sha256sum --quiet --check "$repo/docs/reindex-inputs.sha256"
sha256sum --quiet --check - <<'SHA'
4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb  j/union.sha256
55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3  precision/variants.json
ba8c1f96d41fce5b82bf70ecb5e286fe719cf9cd079842c0b9aa34067b70f6bf  precision/wyckoff.json
58ecce5491bc763c5bcde042f993a59a989113e63215769f7ef5b3822cbcc2ff  precision/train1.jsonl
22a852f723ba8fe37e4ec93aebe425925ec403b11dd1b66220c8ae5603650a7d  precision/train-missing.jsonl
0f13008ba73a0c885d4fa4f99eff6b8094d7fac213ea4c77c0a134511fbb6b93  precision/split/train.json
SHA
cmp "$repo/scripts/replay_observer.py" j/guard/sitecustomize.py
native=$(python -c 'import pathlib, pxrd_cpu, pxrd_rings; print(pathlib.Path(pxrd_cpu.__file__).resolve().parent)')
work=$(python -c 'import sys; print(sys.prefix)')
cd j
[[ ! -e pxrd-challenge/reference && ! -L pxrd-challenge/reference ]] || exit 2
[[ ! -e "$phase.log" && ! -e "../$phase.sha256" ]] || exit 2
mkdir -p cache
export PXRD_AUDIT_SCOPE="$root" PXRD_MAP_PARTS=1
export PXRD_AUDIT_ALLOW="$PWD:$trial/inputs:$trial/precision:$native:$work"
export PYTHONPATH="$PWD/guard:$native:$repo" PYTHONSAFEPATH=1 PYTHONDONTWRITEBYTECODE=1
export XDG_CACHE_HOME="$PWD/cache" MPLCONFIGDIR="$PWD/cache"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1
{
    if [[ "$phase" == primary ]]; then
        bash "$repo/scripts/replay_window.sh" "$trial" ../inputs j ../precision/donor-mask.bin "$jobs"
        bash "$repo/scripts/pool_study.sh" predict j "$jobs" prepare
        bash "$repo/scripts/pool_study.sh" predict j "$jobs" protect
        bash "$repo/scripts/reconsider_study.sh" predict j "$jobs"
        methods=(reindex variants wyckoff bands)
        if [[ "$panel" == oblique ]]; then methods=(reindex variants bands tilt); fi
        if [[ "$panel" == counting ]]; then methods=(reindex variants bands replace tilt); fi
        if [[ "$panel" == regimes ]]; then methods=(reindex variants bands replace tilt fine symprec); fi
        for arm in "${methods[@]}"; do
            bash "$repo/scripts/joint_study.sh" predict j "$jobs" "$arm"
        done
    elif [[ "$phase" == ensemble || "$phase" == branches || "$phase" == routed ]]; then
        bash "$repo/scripts/ensemble_study.sh" "$panel" j "$jobs" "$phase"
    else
        bash "$repo/scripts/joint_study.sh" predict j "$jobs" "$phase"
    fi
} >"$phase.log" 2>&1
[[ "$(realpath pxrd-challenge/inputs)" == "$trial/inputs" ]] || exit 2
grep -q PXRD_AUDIT_ACTIVE "$phase.log"
if grep -Eq 'PXRD_AUDIT_(DENIED|CONFIGURATION_ERROR)' "$phase.log"; then exit 2; fi
grep -c PXRD_AUDIT_ACTIVE "$phase.log"
cd ..
sha256sum --quiet --check - <<<"$inputs"
if [[ "$panel" == regimes ]]; then
    if [[ "$phase" == primary ]]; then
        sha256sum draw.sha256 j/primary.log j/runs/j{fb,bands,replace,tilt,fine,symprec}.sha256 \
            j/rm-j.jsonl j/balance-j.jsonl j/{bands,replace,tilt,fine,symprec}-j/{frozen.sha256,final.jsonl} >primary.sha256
    else
        previous=(primary.sha256)
        if [[ "$phase" != ensemble ]]; then previous+=(ensemble.sha256); fi
        if [[ "$phase" == routed ]]; then previous+=(branches.sha256); fi
        sha256sum "${previous[@]}" "j/$phase.log" "j/runs/j$phase.sha256" \
            "j/$phase-j/frozen.sha256" "j/$phase-j/final.jsonl" >"$phase.sha256"
    fi
elif [[ "$panel" == counting ]]; then
    if [[ "$phase" == primary ]]; then
        sha256sum draw.sha256 j/primary.log j/runs/j{fb,bands,replace,tilt}.sha256 \
            j/rm-j.jsonl j/balance-j.jsonl j/{bands,replace,tilt}-j/{frozen.sha256,final.jsonl} >primary.sha256
    else
        previous=(primary.sha256)
        if [[ "$phase" == branches ]]; then previous+=(fine.sha256 ensemble.sha256); fi
        sha256sum "${previous[@]}" "j/$phase.log" "j/runs/j$phase.sha256" \
            "j/$phase-j/frozen.sha256" "j/$phase-j/final.jsonl" >"$phase.sha256"
    fi
elif [[ "$panel" == oblique && "$phase" == primary ]]; then
    sha256sum draw.sha256 j/primary.log j/runs/j{fb,bands,tilt}.sha256 j/rm-j.jsonl \
        j/balance-j.jsonl j/{bands,tilt}-j/final.jsonl > primary.sha256
elif [[ "$phase" == inclined ]]; then
    sha256sum primary.sha256 j/inclined.log j/runs/jinclined.sha256 j/inclined-j/final.jsonl > inclined.sha256
elif [[ "$phase" == primary ]]; then
    sha256sum draw.sha256 j/primary.log j/runs/j{fb,window,reindex,variants,wyckoff,bands}.sha256 > primary.sha256
else
    sha256sum primary.sha256 j/symprec.log j/runs/jsymprec.sha256 > symprec.sha256
fi
sha256sum --check --quiet "$phase.sha256"
sha256sum "$phase.sha256"
