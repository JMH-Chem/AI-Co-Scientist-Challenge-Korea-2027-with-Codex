#!/usr/bin/env bash
# Input-only staged proposals. The caller chooses only validated families.
set -euo pipefail
bank=${1:?af, n, extended, j, k, l or x}
family=${2:?fbv, substitution, exchange, anchor, partners, co_phases, orbit, vacancy, anrl or ordered}
jobs=${3:-1}
mask=${4:-../precision/donor-mask.bin}
previous=${5:-substitution}
case "$bank" in af|n|extended|j|k|l|x) ;; *) exit 2;; esac
case "$family" in
    fbv|substitution)
        prior="sites-$bank.jsonl"
        parent=fcav ;;
    exchange|anchor|partners|co_phases|orbit|vacancy|anrl|ordered)
        case "$family/$previous" in
            */substitution|anchor/exchange|partners/exchange|partners/anchor|co_phases/exchange|co_phases/anchor|co_phases/partners) ;;
            *) echo "Invalid proposal order" >&2;exit 2;;
        esac
        prior="$previous-$bank/final.jsonl"
        parent=$previous ;;
    *) exit 2;;
esac
tag="$bank$family"
base="rm-$bank.jsonl"
picks="rm-$bank-final.jsonl"
for stage in rm fb fcav "$parent"; do
    sha256sum --check --quiet "runs/$bank$stage.sha256"
done
if [[ "$family" == fbv ]]; then
    proposal="$prior"
else
    expected=2cd16b543e0bdc9778b5a1aad92c5b22a6c098cb11db9b67bc67d94893003718
    if [[ "$family" == anrl ]]; then
        mask=${4:-../precision/anrl.json}
        expected=57111dd924f608fe0498efadf4bf7fa1b87301d66ddf64bc6dff2953c7254015
    elif [[ "$family" == ordered ]]; then
        mask=${4:-../precision/ordered.json}
        expected=ebe205539e7ef27860d20ef75af3ed7a163662d3698958918f83412078297e32
    fi
    printf '%s  %s\n' "$expected" "$mask" | sha256sum --quiet --check -
    out="$family-$bank"
    mkdir "$out"
    python -W ignore -m pxrd.prototypes.complete pxrd-challenge/inputs "$base" "$picks" \
        "$out/raw.jsonl" --donors "$mask" --family "$family" --preserve "$prior" --workers "$jobs"
    python -W ignore -m pxrd.prototypes.confirm pxrd-challenge/inputs "$base" "$out/raw.jsonl" \
        "$out/confirmed.jsonl" --primary "$prior"
    proposal="$out/final.jsonl"
    python -W ignore -m pxrd.prototypes.relax pxrd-challenge/inputs "$base" "$out/confirmed.jsonl" \
        "$proposal" "$out/raw.jsonl" --workers "$jobs"
    sha256sum "$base" "$picks" "$prior" "$mask" "$out/"*.jsonl > "$out/frozen.sha256"
    sha256sum --check --quiet "$out/frozen.sha256"
fi
proof=()
if [[ "$family" == co_phases ]]; then proof=(--evidence "$base"); fi
python -m pxrd.prototypes.freeze "$proposal" "${proof[@]}" --tag "$tag" \
    --fallback "f-$bank.jsonl" "balance-$bank.jsonl" --method balanced
sha256sum --check --quiet "runs/$tag.sha256"
sha256sum "runs/$tag.sha256"
