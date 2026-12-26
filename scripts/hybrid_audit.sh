#!/usr/bin/env bash
# Aggregate post-score diagnostics for a pre-registered public/structure hybrid.
# The two official results must already exist. This script makes no predictions.
set -euo pipefail
reference=$(realpath "${1:?development reference}")
db=${2:?bank}
variant=${3:?comparison}
workers=${4:-1}
case "$db" in af|n|extended|j|k|l|x) ;; *) exit 2;; esac
case "$variant" in
    fbca|fbv|substitution|exchange|anchor|partners|co_phases|orbit|window|layers|gnome|mc3d|mcell|mp_relax|nomad_extra|viva_aflow|vcell|vwindow|lemat_oqmd|nomad_oqmd|nomad_mp|spread|pool|poolspread|anchorwindow|alexwindow|axis|reanchor|protected|adequate|diverse|anrl|ordered|vacancy) ;;
    vnomad|vcollections|reconsider|joint|ortho|reindex|variants|residual|marginal|mono|ablation|fourier|root|fisher|overlap|centering|prefit|shared|wyckoff|partitions|bands|tilt|replace|ensemble|symprec|contact|fine|branches|routed|excess|inclined|combined|color|edit|diversewindow|priority|interstitial) ;;
    *) exit 2 ;;
esac
before="${db}fb_balanced"
after="$db$variant"
fit="f-$db.jsonl"
for name in "$before" "$after"; do
    test -s "$name-results.json" || exit 2
done
for name in "${db}fb" "$after"; do
    sha256sum --quiet --check "runs/$name.sha256"
done
# One public-only error analysis can be reused by several subsequent hybrids.
if [[ ! -s fb-audit.json ]]; then
    python -W ignore -m pxrd.refit.audit "$fit" "$reference" "$before" --workers "$workers" > fb-audit.pending
    mv fb-audit.pending fb-audit.json
fi
python -m pxrd.prototypes.report "$reference" --arm FB . "$before" --arm "$variant" . "$after" \
    > "$variant-pair.json"
python -W ignore -m pxrd.prototypes.outcome "$reference" "$fit" fb-audit.json "$before" "$after" \
    > "$variant-breakdown.json"
python -W ignore -m pxrd.refit.error_groups "$reference" "$fit" "$before" "$after" \
    "$variant-breakdown.json" --workers "$workers" > "$variant-errors.json"
sha256sum fb-audit.json "$variant-pair.json" "$variant-breakdown.json" "$variant-errors.json"
