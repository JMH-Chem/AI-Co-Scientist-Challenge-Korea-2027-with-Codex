#!/usr/bin/env bash
# Run inside precision for synthetic studies; inside ndb or jdb for prediction.
set -euo pipefail
part=${1:?tune, test, predict}
bank=${2:?full, miss, cross or n, j}
jobs=${3:-1}
task=${4:-joint}
# A fifth argument may seal a fully written synthetic prediction after a
# shell interruption. Never use it for development predictions or rescoring.
[[ "$#" -le 5 ]] || exit 2
if [[ "$#" == 5 ]]; then
    [[ "$part" =~ ^(tune|test)$ && "$5" =~ ^[a-f0-9]{64}$ ]] || exit 2
fi
flags=()
extra=()
case "$task" in
    joint|reindex|variants|residual|marginal|mono|ablation|supported|excess|root|fisher|overlap|centering|prefit|shared|wyckoff|symprec|bands|wide|fine|replace|tilt|triclinic|isotropic|witness|inclined|partitions) ;;
    ortho) flags=(--ortho) ;;
    *) exit 2 ;;
esac
case "$part" in
    tune|test)
        key="$part-$bank"
        inputs="split/$part"
        fit="$part-metric-$bank.jsonl"
        lib=.
        case "$bank" in
            full) shift_kind=none ;;
            miss) shift_kind=single ;;
            cross)
                inputs="../afdb/cross/$part"
                fit="cross-$part-scale.jsonl"
                shift_kind=source ;;
            *) exit 2 ;;
        esac ;;
    predict)
        case "$bank" in n|j) ;; *) exit 2 ;; esac
        for stage in rm fb fcav fbv substitution window; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
        key="$bank"
        inputs=pxrd-challenge/inputs
        fit="rm-$key.jsonl"
        lib=../precision ;;
    *) exit 2 ;;
esac
control="window-$key"
if [[ "$task" == reindex ]]; then
    control="reconsider-$key"
    flags=(--reindex "$lib/alex.json")
    extra=("$lib/alex.json" "$control/frozen.sha256")
    if [[ "$part" == predict ]]; then
        for stage in protected reconsider; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
    fi
elif [[ "$task" =~ ^(mono|ablation|supported|excess|root|fisher|overlap|centering|prefit|shared|wyckoff|symprec|bands|wide|fine|replace|tilt|triclinic|isotropic|witness|inclined|partitions)$ ]]; then
    control="variants-$key"
    flags=("--$task")
    extra=("$control/frozen.sha256")
    if [[ "$task" == fine || "$task" == symprec || "$task" =~ ^(supported|excess)$ ]]; then
        control="bands-$key"
        extra=("$control/frozen.sha256")
        if [[ "$part" == predict ]]; then
            sha256sum --check --quiet "runs/${bank}bands.sha256"
        fi
    elif [[ "$task" =~ ^(replace|tilt|triclinic|isotropic|witness|inclined)$ ]]; then
        control="bands-$key"
        extra=("$control/frozen.sha256")
        if [[ "$task" == inclined ]]; then
            flags+=("$lib/inclined.json")
            extra+=("$lib/inclined.json")
            pin=$(python -c 'from pxrd.prototypes.mono_sources import INCLINED; print(INCLINED)')
            printf '%s  %s\n' "$pin" "$lib/inclined.json" | sha256sum --quiet --check -
        fi
        if [[ "$part" == predict ]]; then
            sha256sum --check --quiet "runs/${bank}bands.sha256"
            extra+=( "balance-$key.jsonl" )
            if [[ "$task" =~ ^(tilt|isotropic|triclinic|inclined)$ ]]; then flags+=( --public "balance-$key.jsonl" ); fi
        fi
    fi
    if [[ "$task" =~ ^(root|fisher|overlap|centering|prefit|shared|bands|wide|fine|supported|excess|replace|witness)$ ]]; then
        if [[ "$task" =~ ^(bands|wide|fine|supported|excess|replace|witness)$ ]]; then
            flags+=( "$lib/alex.json" "$lib/variants.json" "$lib/wyckoff.json" )
            if [[ "$task" =~ ^(supported|excess)$ ]]; then
                flags+=( "$lib/mono.json" )
                extra+=( "$lib/mono.json" )
                mono=$(python -c 'from pxrd.prototypes.mono_sources import DIGEST; print(DIGEST)')
                printf '%s  %s\n' "$mono" "$lib/mono.json" | sha256sum --quiet --check -
                if [[ "$part" == predict ]]; then extra+=( "balance-$key.jsonl" ); fi
            fi
            if [[ "$part" == predict && "$task" =~ ^(replace|witness|supported|excess)$ ]]; then
                flags+=( --public "balance-$key.jsonl" )
            fi
            extra+=( "$lib/wyckoff.json" )
            printf '%s  %s\n' ba8c1f96d41fce5b82bf70ecb5e286fe719cf9cd079842c0b9aa34067b70f6bf \
                "$lib/wyckoff.json" | sha256sum --quiet --check -
        else
            flags+=( "$lib/alex.json" "$lib/variants.json" )
        fi
        extra+=( "$lib/alex.json" "$lib/variants.json" )
        printf '%s  %s\n' 2cebcac0f298e13b8a5a12183eebb50dea6d8f4a8487c30ad0ba5fe1b143c081 "$lib/alex.json" \
            55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3 "$lib/variants.json" \
            | sha256sum --quiet --check -
    fi
    if [[ "$part" == predict ]]; then
        for stage in protected reconsider reindex variants; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
    fi
elif [[ "$task" == variants || "$task" == residual || "$task" == marginal ]]; then
    control="reindex-$key"
    flags=(--variants)
    extra=("$control/frozen.sha256")
    if [[ "$task" == residual || "$task" == marginal ]]; then
        flags=("--$task" "$lib/alex.json")
        extra+=("$lib/alex.json")
    fi
    if [[ "$part" == predict ]]; then
        for stage in protected reconsider reindex; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
    fi
fi
primary="$control/final.jsonl"
sha256sum --check --quiet "$control/frozen.sha256"
for file in "$fit" "$primary"; do
    grep -Fqx "$(sha256sum "$file")" "$control/frozen.sha256"
done
donors="$lib/axis-templates.json"
expected=0c6f75ca0b6adbb6e6541dc98bf4361ceb78e5dbd7793ce954d1b2b7c87bc130
if [[ "$task" == ortho || "$task" == isotropic ]]; then
    donors="$lib/alex.json"
    expected=2cebcac0f298e13b8a5a12183eebb50dea6d8f4a8487c30ad0ba5fe1b143c081
elif [[ "$task" == triclinic ]]; then
    donors="$lib/triclinic.json"
    expected=$(python -c 'from pxrd.prototypes.triclinic import DIGEST; print(DIGEST)')
elif [[ "$task" == partitions ]]; then
    donors="$lib/partitions.json"
    expected=$(python -c 'from pxrd.prototypes.partitions import DIGEST; print(DIGEST)')
elif [[ "$task" == symprec ]]; then
    donors="$lib/symprec.json"
    expected=$(python -c 'from pxrd.prototypes.symprec import DIGEST; print(DIGEST)')
elif [[ "$task" == wyckoff ]]; then
    donors="$lib/wyckoff.json"
    expected=$(python -c 'from pxrd.prototypes.wyckoff import DIGEST; print(DIGEST)')
elif [[ "$task" =~ ^(mono|tilt|inclined)$ ]]; then
    donors="$lib/mono.json"
    expected=$(python -c 'from pxrd.prototypes.mono_sources import DIGEST; print(DIGEST)')
elif [[ "$task" == variants || "$task" == ablation ]]; then
    donors="$lib/variants.json"
    expected=55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3
fi
printf '%s  %s\n' "$expected" "$donors" | sha256sum --quiet --check -
out="$task-$key"
joint_inputs() {
    sha256sum "$fit" "$primary" "$inputs"/{samples.json,profiles.npz} "$donors" \
        "$lib"/{anrl,ordered}.json "${extra[@]}"
}
if [[ "$#" == 5 ]]; then
    [[ -d "$out" && ! -L "$out" && ! -e "$out/summary.json" && ! -L "$out/summary.json" ]] || exit 2
    [[ -f "$out/final.jsonl" && ! -L "$out/final.jsonl" && ! -L "$out/frozen.sha256" ]] || exit 2
    joint_inputs | cmp - "$out/frozen.sha256"
    printf '%s  %s\n' "$5" "$out/final.jsonl" | sha256sum --quiet --check -
    python - "$inputs/samples.json" "$out/final.jsonl" <<'PY'
import json
from pathlib import Path
import sys

samples, predictions = map(Path, sys.argv[1:])
ids = [row["sample_id"] for row in json.loads(samples.read_bytes())]
with predictions.open() as rows:
    actual = [json.loads(row)[0] for row in rows]
if not ids or len(set(ids)) != len(ids) or actual != ids:
    raise ValueError("incomplete or reordered synthetic predictions")
PY
    echo "verified complete unscored synthetic predictions: $out"
else
    mkdir "$out"
    joint_inputs >"$out/frozen.sha256"
    python -W ignore -m pxrd.prototypes.joint "$inputs" "$fit" "$primary" "$donors" \
        "$out/final.jsonl" --workers "$jobs" "${flags[@]}"
fi
sha256sum "$out/final.jsonl" >>"$out/frozen.sha256"
if [[ "$task" =~ ^(bands|replace|tilt|isotropic|triclinic)$ && "$part" != predict ]]; then
    compare=()
    if [[ "$task" =~ ^(replace|tilt|isotropic|triclinic)$ ]]; then compare=(--replace); fi
    python -m pxrd.prototypes.bands "$fit" "$primary" "$out/final.jsonl" "$out/ceiling.jsonl" "${compare[@]}"
    sha256sum "$out/ceiling.jsonl" >>"$out/frozen.sha256"
fi
sha256sum --check --quiet "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    tag="${bank}${task}"
    python -W ignore -m pxrd.prototypes.freeze "$out/final.jsonl" --tag "$tag" --evidence "$fit" \
        --fallback "f-$bank.jsonl" "balance-$bank.jsonl" --method balanced --fraction 0.60
    sha256sum --check --quiet "runs/$tag.sha256"
    sha256sum "runs/$tag.sha256"
else
    manifest=$(realpath "$inputs.json")
    previous=$(realpath "$primary")
    if [[ "$task" == wide ]]; then
        # This sibling is opened only after the WIDE decisions have been frozen.
        peer="bands-$key"
        list="$peer/frozen.sha256"
        grep -F "  $list" "$(dirname "$0")/../docs/bands-inputs.sha256" | sha256sum --quiet --check -
        sha256sum --check --quiet "$list"
        # Same public hypotheses, six libraries, scans and VARIANTS decisions.
        head -n -1 "$out/frozen.sha256" | cmp - <(head -n -2 "$list")
        grep -Fqx "$(sha256sum "$peer/final.jsonl")" "$list"
        previous=$(realpath "$peer/final.jsonl")
    elif [[ "$task" == inclined ]]; then
        # Compare with the original TILT only after both lists are frozen.
        peer="tilt-$key"
        list="$peer/frozen.sha256"
        grep -Fqx "$(sha256sum "$list")" "$(dirname "$0")/../docs/tilt-inputs.sha256"
        sha256sum --check --quiet "$list"
        # Remove extra library and prediction vs TILT prediction and its control.
        head -n -2 "$out/frozen.sha256" | cmp - <(head -n -2 "$list")
        grep -Fqx "$(sha256sum "$peer/final.jsonl")" "$list"
        previous=$(realpath "$peer/final.jsonl")
    fi
    proposal=$(realpath "$out/final.jsonl")
    evidence=$(realpath "$fit")
    (
        if [[ "$bank" == cross ]]; then cd ../afdb; fi
        python -W ignore -m pxrd.prototypes.paired "$manifest" "$previous" "$proposal" "$evidence" \
            --shift "$shift_kind" --workers "$jobs"
    ) >"$out/summary.json"
    if [[ "$task" == inclined ]]; then
        reference=$(realpath "$primary")
        (
            if [[ "$bank" == cross ]]; then cd ../afdb; fi
            python -W ignore -m pxrd.prototypes.paired "$manifest" "$reference" "$proposal" "$evidence" \
                --shift "$shift_kind" --workers "$jobs"
        ) >"$out/bands.json"
    fi
    if [[ "$task" =~ ^(bands|replace|tilt|isotropic|triclinic)$ ]]; then
        ceiling=$(realpath "$out/ceiling.jsonl")
        (
            if [[ "$bank" == cross ]]; then cd ../afdb; fi
            python -W ignore -m pxrd.prototypes.paired "$manifest" "$ceiling" "$proposal" "$evidence" \
                --shift "$shift_kind" --workers "$jobs"
        ) >"$out/increment.json"
    fi
fi
