#!/usr/bin/env bash
# Run in the original DB folder, using only the synthetic mixtures.
set -euo pipefail
split=${1:?Specify tune or test}
case "$split" in
    tune|test) ;;
    *) echo "A synthetic tune or test partition is required." >&2; exit 2;;
esac
data="q-$split"
mkdir -- "$data"
# Expected prefixes for the three candidate passes, complete first and masked second.
qargs=()
for mode in base scale guard; do
    for condition in full miss; do
        path="$split-$mode-$condition"
        qargs+=(--predict "$path.jsonl" "$path-pred.probs" "$data/$mode-$condition.jsonl")
    done
done
python -m pxrd.refit.robust train1.jsonl train-missing.jsonl split/train.json "${qargs[@]}"
for condition in full miss; do
    trial=()
    if [[ "$condition" == miss ]]; then
        trial+=(--masked)
    fi
    for mode in base scale guard; do
        trial+=(--arm "${mode}_P" "$split-$mode-$condition-pred.jsonl" mixed)
        for method in robust gated; do
            trial+=(--arm "${mode}_$method" "$data/$mode-$condition.jsonl" "$method")
        done
    done
    python -m pxrd.refit.paired "split/$split.json" "$split-scale-$condition.jsonl" \
        "${trial[@]}" > "$data/$condition.json"
done
python - "$data" <<'PY'
import json
import sys
from pathlib import Path

root = Path(sys.argv[1])
full, miss = (json.loads((root / (key + ".json")).read_text())["all"] for key in ("full", "miss"))
for key in full:
    if key.endswith("_ok"):
        name = key[:-3]
        print(name, *(s[name + "_" + v] for s in (full, miss) for v in ("ok", "gain", "loss")),
              full[key]*3 + miss[key])
PY
