#!/usr/bin/env bash
# Independently generate candidates from frozen SUB or WINDOW decisions.
# Keep the synthetic reference outside the prediction and freezing steps.
set -euo pipefail
part=${1:?tune, test or predict}
bank=${2:?full, miss, cross, n, j or x}
jobs=${3:-1}
task=${4:-compare}
case "$part" in
    tune|test)
        key="$part-$bank"
        inputs="split/$part"
        fit="$part-metric-$bank.jsonl"
        picks="m-$part/$bank.jsonl"
        masks=.
        sub="substitute-$key"
        case "$bank" in
            full) shift_kind=none ;;
            miss) shift_kind=single ;;
            cross)
                inputs="../afdb/cross/$part"
                fit="cross-$part-scale.jsonl"
                picks="cross-$part-q.jsonl"
                shift_kind=source ;;
            *) exit 2 ;;
        esac ;;
    predict)
        case "$bank" in n|j|x) ;; *) exit 2 ;; esac
        for stage in rm fb fcav fbv substitution window; do
            sha256sum --check --quiet "runs/$bank$stage.sha256"
        done
        key="$bank"
        inputs=pxrd-challenge/inputs
        fit="rm-$key.jsonl"
        picks="rm-$key-final.jsonl"
        masks=../precision
        sub="substitution-$key" ;;
    *) exit 2 ;;
esac
primary="$sub/final.jsonl"
control="window-$key"
sha256sum --check --quiet "$sub/frozen.sha256"
families=(exchange anchor partners co_phases orbit vacancy anrl)
single=false
case "$task" in
    anchorwindow) families=(anchor); single=true ;;
    reanchor|alexwindow|axis|interstitial)
        sha256sum --quiet --check "$control/frozen.sha256"
        primary="$control/final.jsonl"
        if [[ "$task" == alexwindow ]]; then families=(alex); else families=("$task"); fi
        single=true ;;
esac
extra=()
raw="pool-raw-$key"
mkdir -p "$raw"
for family in "${families[@]}"; do
    aux=()
    donors="$masks/donor-mask.bin"
    expected=2cd16b543e0bdc9778b5a1aad92c5b22a6c098cb11db9b67bc67d94893003718
    if [[ "$family" == anrl ]]; then
        donors="$masks/anrl.json"
        expected=57111dd924f608fe0498efadf4bf7fa1b87301d66ddf64bc6dff2953c7254015
    elif [[ "$family" == alex ]]; then
        donors="$masks/alex.json"
        expected=2cebcac0f298e13b8a5a12183eebb50dea6d8f4a8487c30ad0ba5fe1b143c081
    elif [[ "$family" == axis ]]; then
        donors="$masks/axis-templates.json"
        aux=("$masks/anrl.json" "$masks/ordered.json")
        expected=0c6f75ca0b6adbb6e6541dc98bf4361ceb78e5dbd7793ce954d1b2b7c87bc130
    fi
    if [[ "$part" != predict ]]; then donors=${donors#./}; fi
    printf '%s  %s\n' "$expected" "$donors" | sha256sum --quiet --check -
    cache="$family-$key"
    path="$raw/$family.jsonl"
    manifest="$raw/$family.sha256"
    # A previous independent experiment is reusable only when it was run
    # from the same parent. Never take an arm whose parent was sequential.
    if [[ -f "$cache/frozen.sha256" ]] && grep -Fqx "$(sha256sum "$primary")" "$cache/frozen.sha256" &&
       [[ ! -e "$manifest" && ! -e "$path" ]]; then
        path="$cache/raw.jsonl"
        manifest="$cache/frozen.sha256"
    fi
    if [[ "$family" == "$task" || "$task" == prepare || "$task" == alexwindow ]]; then
        if [[ ! -e "$manifest" ]]; then
            python -W ignore -m pxrd.prototypes.complete "$inputs" "$fit" "$picks" "$path" \
                --donors "$donors" --family "$family" --preserve "$primary" --workers "$jobs"
            sha256sum "$fit" "$picks" "$primary" "$donors" "$path" "${aux[@]}" >"$manifest"
        fi
    elif [[ "$task" != compare && "$task" != spread && "$task" != protect && "$task" != adequate && "$task" != anchorwindow ]]; then
        continue
    fi
    sha256sum --check --quiet "$manifest"
    for name in "$fit" "$picks" "$primary" "$donors" "$path" "${aux[@]}"; do
        grep -Fqx "$(sha256sum "$name")" "$manifest"
    done
    extra+=("$path")
    if [[ "$family" == "$task" && "$single" != true ]]; then exit 0; fi
done
[[ ${#extra[@]} == "${#families[@]}" ]] || exit 2
if [[ "$task" == prepare ]]; then exit 0; fi
stage=pool
fraction=0.60
flags=()
if [[ "$task" == protect || "$task" == adequate || "$single" == true ]]; then
    stage=protected
    if [[ "$task" == adequate ]]; then stage=adequate; fi
    if [[ "$single" == true ]]; then stage="$task"; fi
    flags=(--protect-window)
    primary="$control/final.jsonl"
fi
if [[ "$task" == spread ]]; then
    stage=poolspread
    fraction=0.25
    flags=(--spread)
    sha256sum --check --quiet "pool-$key/frozen.sha256"
    primary="pool-$key/final.jsonl"
    control="spread-$key"
    if [[ "$part" == predict ]]; then
        for suffix in pool spread; do sha256sum --check --quiet "runs/$bank$suffix.sha256"; done
    fi
fi
sha256sum --check --quiet "$control/frozen.sha256"
out="$stage-$key"
mkdir "$out"
branches=("cubic-$key.jsonl" "axial-$key.jsonl" "public-$key.jsonl" "$sub/raw.jsonl" "${extra[@]}")
if [[ "$single" == true ]]; then
    # Screen this challenger alone against the preserved WINDOW decisions.
    branches=("${extra[@]}")
    for file in "$fit" "$sub/final.jsonl" "$primary"; do
        grep -Fqx "$(sha256sum "$file")" "$control/frozen.sha256"
    done
fi
sha256sum "$fit" "$picks" "$primary" "$control/final.jsonl" "${branches[@]}" > "$out/frozen.sha256"
proposal="$out/final.jsonl"
if [[ "$task" == adequate || "$task" == interstitial ]]; then proposal="$out/candidates.jsonl"; fi
python -W ignore -m pxrd.prototypes.window "$inputs" "$fit" "$primary" "$proposal" \
    "${branches[@]}" "${flags[@]}"
if [[ "$task" == adequate || "$task" == interstitial ]]; then
    # Recompute the proposal from input data even if a comparison arm was
    # ineligible for evaluation. Only the filtered choices go to paired.
    python -W ignore -m pxrd.prototypes.adequacy "$fit" "$primary" "$proposal" "$out/final.jsonl"
    sha256sum "$proposal" >>"$out/frozen.sha256"
fi
sha256sum "$out/final.jsonl" >>"$out/frozen.sha256"
sha256sum --check --quiet "$out/frozen.sha256"
sha256sum "$out/frozen.sha256"
if [[ "$part" == predict ]]; then
    tag="$bank$stage"
    python -W ignore -m pxrd.prototypes.freeze "$out/final.jsonl" --tag "$tag" --evidence "$fit" \
        --fallback "f-$bank.jsonl" "balance-$bank.jsonl" --method balanced --fraction "$fraction"
    sha256sum --check --quiet "runs/$tag.sha256"
    sha256sum "runs/$tag.sha256"
else
    manifest=$(realpath "$inputs.json")
    eval_flags=()
    if [[ "$task" == spread ]]; then eval_flags=(--spread); fi
    previous=$(realpath "$control/final.jsonl")
    pooled=$(realpath "$out/final.jsonl")
    evidence=$(realpath "$fit")
    (
        if [[ "$bank" == cross ]]; then cd ../afdb; fi
        python -W ignore -m pxrd.prototypes.paired "$manifest" "$previous" "$pooled" "$evidence" \
            --shift "$shift_kind" --workers "$jobs" "${eval_flags[@]}"
    ) > "$out/summary.json"
fi
