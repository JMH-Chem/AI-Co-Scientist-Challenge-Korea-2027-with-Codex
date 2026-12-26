#!/usr/bin/env bash
# Recheck only the selected registered development ZIP in a fresh directory.
# Usage: bash grade_j_reindex.sh ZIP OFFICIAL_PACKAGE SCORE_PYTHON NEW_DIRECTORY [reindex|variants|wyckoff|bands|n-reindex|n-variants|n-wyckoff|n-bands]
set -euo pipefail
umask 077
[[ $# == 4 || $# == 5 ]] || exit 2
case "${5-reindex}" in
    reindex)
        zip_hash=3387e388546b33eb9d51a4c12096a38c1f6bc298589e10068e1609155b0858c3
        grade_hash=9b167ca76d7ac67de16397a2a4408eca3a2018f76b49e373e802c9aad9619821 ;;
    variants)
        zip_hash=18b8e6d6340b7d9f9284a2b89e2e31da2ce63b267a8d7e475432c2480a3ad50b
        grade_hash=6e3f13cc95b7a6a8f929fc1214008a3fa4acbb624b7a2bbb17e9e2ca9fed327a ;;
    n-reindex)
        zip_hash=b3b1940dadb717908ccf378efac388b74d4a5295fb94f1e04b0cbf7da4ea8481
        grade_hash=1bdb7b78e5b88ac95c05a7149fc669bef92dcc90ed367a58c247b9c964067c3c ;;
    n-variants)
        zip_hash=75b2a9aecee5aabeeaea3689df9ece41e6773ca4467783536900181608063a1c
        grade_hash=d2ab0a6ba53d6589c1a5fca7a53bc19ed3e862a938f3afdf491003084aa0dec7 ;;
    wyckoff)
        zip_hash=72abe11988f86d735ae3ff8091b4d3934f6b68390db69a109b700fb0af19829c
        grade_hash=86fd81e58b60a11fbd4a36ccea447b655efffef17608aeb506dcae0a6dd8d39e ;;
    bands)
        zip_hash=56e2ba775d350c06238bdd3674e4c4b9586485453f1a70fdd061fa18fd78c859
        grade_hash=358ee5088ac9378e9f96e7d841fad03de05f6bf2db901bcf7f0a9bdecb4b53ed ;;
    n-wyckoff)
        zip_hash=fe6a1e2c295e757a6ce512f20aecc182fb67f61736dfedde1ad5047b9a3af137
        grade_hash=f937cd507e849b55e37a261ed4f5d009208462c13e8ca9bcb8d40e82d2927dcd ;;
    n-bands)
        zip_hash=3a0b075cda9e747930476c2ad7d3d2569272f7b0adf3b10a930ad80b80561be4
        grade_hash=41e68719b4351c7b356b85e66c1f9933a7f519f1c3f90b5a90f8cf48c65d8216 ;;
    *) exit 2 ;;
esac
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
verify "$archive" "$zip_hash"
verify "$dev/SHA256SUMS-val" fd340ff524320a5d2e6aad587dec7a0e18d43f39e3e71bb3224dfcee6e371d3f
(cd "$dev" && sha256sum --check --quiet SHA256SUMS-val)
mkdir -- "$out"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
export MPLCONFIGDIR="$out/cache" XDG_CACHE_HOME="$out/cache"
unset PYTHONPATH PYTHONHOME
"$python" -I -m zipfile -e "$archive" "$out/submitted"
"$python" -I "$dev/score_submission.py" "$out/submitted" >"$out/result.json" 2>"$out/score.log"
verify "$out/result.json" "$grade_hash"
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
