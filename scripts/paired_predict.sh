#!/usr/bin/env bash
# Shared prediction stages for the original experiment and input-only replay.
set -euo pipefail
[[ $# == 1 && "${JOBS:-}" =~ ^[1-9][0-9]*$ ]] || exit 2
python=$1
for path in runs beam.jsonl synthetic_counts.npz rank_train.json paired.jsonl paired_summary.json count_probs.json stage_fits.json proposals.json; do
    if [[ -e "$path" || -L "$path" ]]; then echo "use a fresh workdir, found $path" >&2; exit 1; fi
done
"$python" - <<'PY'
import sqlite3
from pxrd.expand.sparse import SparseBank

db = sqlite3.connect('file:expanded.db?mode=ro', uri=True)
n = db.execute('select count(*) from systems').fetchone()[0]
if n != 3983209 or len(SparseBank().groups) != n:
    raise ValueError("check development DB and index sizes")
PY

run_step() {
    printf '\n%s %s\n' "$(date -u +%FT%TZ)" "$*"
    time "$@"
}

run_step "$python" -m pxrd.select pursuit
run_step "$python" -m pxrd.search.beam
run_step "$python" -m pxrd.search.stages
run_step "$python" -m pxrd.search.count --simulate
run_step "$python" -m pxrd.search.physics
run_step "$python" -m pxrd.search.manifest rank_train.json
run_step "$python" -m pxrd.search.paired --training rank_train.json --workers "$JOBS"

# Freeze all submissions before running any validation or post-hoc analysis.
find runs -type f \( -name predictions.json -o -name '*.cif' \) -print0 | LC_ALL=C sort -z | xargs -0 sha256sum > runs/frozen.sha256
