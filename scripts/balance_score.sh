#!/usr/bin/env bash
# Run after publishing the prediction digests in the experiment notes.
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
dev=$(realpath "${1:?development package}")
interpreter=${2:?scoring interpreter}
db=${3:?bank}
jobs=${4:-2}
case "$db" in af|n|extended|j) ;; *) exit 2;; esac
base="${db}f_contrast_wls"
before="${db}fca"
balanced="${db}fb_balanced"
after="${db}fbca"
for file in f fca fb fbca; do sha256sum --quiet --check "runs/$db$file.sha256"; done
test -s "$base-results.json" && test -s "$before-results.json" || exit 2
python - "$base" "$before" "$balanced" "$after" <<'PY'
from pathlib import Path
import sys
from pxrd.refit.changes import report
folders = [Path("runs") / name for name in sys.argv[1:]]
for row in report(folders):
    a, b = Path(row["first"]), Path(row["second"])
    if b in folders[2:] and row["changed"] < 2:
        raise ValueError("review small changes separately")
    if (a, b) in zip(folders[:2], folders[2:]) and row["count_changed"]:
        raise ValueError("weak phase ranking must preserve the corresponding depth")
PY
env -u PYTHONPATH bash "$root/score_frozen.sh" "$dev" "$interpreter" "runs/${db}fb.sha256" "$balanced"
env -u PYTHONPATH bash "$root/score_frozen.sh" "$dev" "$interpreter" "runs/${db}fbca.sha256" "$after"
python -m pxrd.prototypes.report "$dev/reference" --arm F . "$base" --arm FCA . "$before" \
    --arm FB . "$balanced" --arm FBCA . "$after" > fb-report.json
python -W ignore -m pxrd.refit.audit "f-$db.jsonl" "$dev/reference" "$balanced" \
    --compare "F=$base-results.json" --workers "$jobs" > fb-audit.json
python -W ignore -m pxrd.prototypes.outcome "$dev/reference" "f-$db.jsonl" \
    fb-audit.json "$balanced" "$after" > fbca-breakdown.json
