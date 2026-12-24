#!/usr/bin/env bash
# Run in the external inference folder. The first two arguments identify the
# untouched official package and the pinned scoring interpreter.
set -euo pipefail
package=$(realpath "$1")
interpreter=$2
manifest=$3
shift 3
if (( $# == 0 )); then
    echo "Specify a frozen submission name" >&2
    exit 2
fi
(cd "$package" && sha256sum --check --quiet SHA256SUMS-val)
sha256sum --check --quiet "$manifest"
for name in "$@"; do
    test -f "runs/$name/predictions.json"
    grep -Fq "  runs/$name/predictions.json" "$manifest"
    if [[ -e "$name-results.json" ]]; then
        echo "Refusing to replace $name-results.json" >&2
        exit 1
    fi
done
for name in "$@"; do
    "$interpreter" "$package/score_submission.py" "$PWD/runs/$name" \
      > "$name-results.partial" 2> "$name-score.log"
    "$interpreter" -c 'import json,sys
with open(sys.argv[1]) as f:
    d=json.load(f)
if d["total"] != len(d["samples"]) or d["correct"]!=sum(d["samples"].values()):
    raise RuntimeError("invalid result")
print(sys.argv[1], d["correct"], d["total"], d["by_phase_count"])' "$name-results.partial"
    mv -- "$name-results.partial" "$name-results.json"
    sha256sum "$name-results.json"
done
sha256sum --check --quiet "$manifest"
