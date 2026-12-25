#!/usr/bin/env bash
# Recheck only the published development ZIP in a fresh external directory.
# Usage: bash grade_j_reindex.sh ZIP OFFICIAL_PACKAGE SCORE_PYTHON NEW_DIRECTORY
set -euo pipefail
[[ $# == 4 ]] || { echo "Expected ZIP, official package, scoring Python and new output path" >&2; exit 2; }
archive=$(realpath -e -- "$1")
dev=$(realpath -e -- "$2")
python=$(realpath -s -- "$3")  # preserve the venv interpreter symlink
out=$(realpath -ms -- "$4")
[[ -f "$archive" && -x "$python" && ! -e "$out" && ! -L "$out" ]] || exit 2
verify() {
    [[ $(sha256sum < "$1" | cut -c1-64) == "$2" ]] || {
        echo "Unexpected SHA-256 for $1" >&2; exit 2
    }
}
verify "$archive" 3387e388546b33eb9d51a4c12096a38c1f6bc298589e10068e1609155b0858c3
verify "$dev/SHA256SUMS-val" fd340ff524320a5d2e6aad587dec7a0e18d43f39e3e71bb3224dfcee6e371d3f
(cd "$dev" && sha256sum --check --quiet SHA256SUMS-val)
mkdir -- "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$out/cache" XDG_CACHE_HOME="$out/cache"
unset PYTHONPATH PYTHONHOME
"$python" -I -m zipfile -e "$archive" "$out/submitted"
"$python" -I "$dev/score_submission.py" "$out/submitted" >"$out/result.json" 2>"$out/score.log"
verify "$out/result.json" 9b167ca76d7ac67de16397a2a4408eca3a2018f76b49e373e802c9aad9619821
"$python" -I - "$out/result.json" <<'PY'
import json, sys
with open(sys.argv[1]) as handle:
    score = json.load(handle)
if score["total"] != len(score["samples"]) or score["correct"] != sum(score["samples"].values()):
    raise ValueError("inconsistent official result")
print(f"{score['correct']}/{score['total']} ({score['correct'] / score['total']:.2%})")
print(score["by_phase_count"])
PY
sha256sum "$out/result.json"
