#!/usr/bin/env bash
# Run an explicit subset of a registered prediction plan after publishing its digest.
set -euo pipefail
scripts=$(cd "$(dirname "$0")" && pwd)
package=$(realpath "$1")
interpreter=$2
tag=$3
manifest=$4
expected=$5
shift 5
[[ "$expected" =~ ^[a-f0-9]{64}$ ]] && [[ "$#" -ge 1 ]] || exit 2
printf '%s  %s\n' "$expected" "$manifest" | sha256sum --quiet --check -
selection=$(python - "$manifest" "$tag" "$@" <<'PY'
import json
import sys
from pathlib import Path
from pxrd.refit.lineup import RUNS, digest

plan, tag, *arms = sys.argv[1:]
data = json.loads(Path(plan).read_text())
if tag not in ("af", "n", "extended", "j", "k", "l", "x") or len(arms) != len(set(arms)):
    raise ValueError("unknown bank or repeated comparison")
for requested in arms:
    item = data[tag + "-" + requested]
    if item["action"] != "score" or item.get("changed", 2) < 2:
        raise ValueError("excluded comparison")
    suffix, arm = RUNS[requested]
    stem = tag + ("1" if tag == "af" and requested == "P" else suffix)
    path = Path("runs", stem + ".sha256")
    name = stem + arm
    if (item["name"], item["stem"], item["sha256"]) != (name, stem, digest(path)):
        raise ValueError("registered prediction changed")
    if Path(name + "-results.json").exists():
        raise FileExistsError(name)
    print(path, name)
PY
)
while read -r record name; do
    env -u PYTHONPATH bash "$scripts/score_frozen.sh" "$package" "$interpreter" "$record" "$name"
done <<<"$selection"
printf '%s  %s\n' "$expected" "$manifest" | sha256sum --quiet --check -
