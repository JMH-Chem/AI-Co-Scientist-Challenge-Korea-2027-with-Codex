#!/usr/bin/env bash
# Run from the base workspace only after publishing registration.json's digest.
set -euo pipefail
umask 077
[[ $# == 3 && "$1" =~ ^[0-9a-f]{64}$ ]] || exit 2
pin=$1
dev=$(realpath -e -- "$2")
interpreter=$(realpath -s -- "$3")
[[ -x "$interpreter" ]] || exit 2
dest=devfeatures
check() {
    printf '%s  %s\n' "$1" "$2" | sha256sum --check --quiet -
}
check "$pin" "$dest/registration.json"
expected=$(python - <<'PY'
from pxrd.search import feature_register as study
doc = study.read(study.FOLDER / "registration.json")
print(doc["frozen"])
PY
)
python -m pxrd.search.feature_register "$dest/previous.tsv" "$expected" | cmp - "$dest/registration.json"
check "$pin" "$dest/registration.json"
methods=$(python - <<'PY'
from pxrd.search import feature_register as study
doc = study.read(study.FOLDER / "registration.json")
for arm in study.NEW:
    if doc["decisions"][arm]["action"] == "score":
        print(study.name(arm))
PY
)
check fd340ff524320a5d2e6aad587dec7a0e18d43f39e3e71bb3224dfcee6e371d3f "$dev/SHA256SUMS-val"
(cd "$dev" && sha256sum --quiet --check SHA256SUMS-val)
unset PYTHONHOME PYTHONPATH
cd "$dest"
export OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export XDG_CACHE_HOME="$PWD/cache" MPLCONFIGDIR="$PWD/cache"
set -C
for name in $methods; do
    case "$name" in retry_d0|retry_c40|retry_c0) ;; *) exit 2 ;; esac
    [[ ! -e "$name-results.json" && ! -L "$name-results.json" ]] || exit 2
    sha256sum --quiet --check "runs/$name.sha256"
    "$interpreter" -I "$dev/score_submission.py" "$PWD/runs/$name" \
        >"$name-results.partial" 2>"$name-score.log"
    "$interpreter" -I - "$name-results.partial" <<'PY'
import json,sys
with open(sys.argv[1]) as f:
    result = json.load(f)
if not (
    len(result["samples"]) == result["total"] == 2000
    and sum(result["samples"].values()) == result["correct"]
    and sum(row["correct"] for row in result["by_phase_count"].values()) == result["correct"]
):
    raise ValueError("inconsistent official result")
print(sys.argv[1],result["correct"], result["by_phase_count"])
PY
    sha256sum --quiet --check "runs/$name.sha256"
    mv -n -- "$name-results.partial" "$name-results.json"
    sha256sum "$name-results.json"
done
