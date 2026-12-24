#!/usr/bin/env bash
# Run inside the extended AFLOW bank. Inference takes place inside the original bank.
set -euo pipefail
original=$(realpath "${1:?original inference directory}")
setname=${2:?choose tune or test}
workers=${3:-2}
stage=${4:-prepare}
case "$setname" in
    tune|test) ;;
    *) echo "Use synthetic data only" >&2; exit 2;;
esac
folder=$(realpath cross)
name="cross-$setname"
if [[ "$stage" == prepare ]]; then
    python -m pxrd.refit.simulate "$folder" "$setname" --workers "$workers"
    (
        cd "$original"
        python -m pxrd.refit.run "$folder/$setname" "$name-base.jsonl" --retain --workers "$workers"
        python -m pxrd.refit.select train1.jsonl split/train.json "$name-base.jsonl" "$name-base-pred.jsonl"
        python -m pxrd.refit.rescue "$folder/$setname" "$name-base.jsonl" "$name-scale.jsonl" --workers "$workers"
        python -m pxrd.refit.select train1.jsonl split/train.json "$name-scale.jsonl" "$name-scale-pred.jsonl"
        python -m pxrd.refit.robust train1.jsonl train-missing.jsonl split/train.json \
            --predict "$name-scale.jsonl" "$name-scale-pred.probs" "$name-q.jsonl"
    )
elif [[ "$stage" != reuse ]]; then
    echo "Choose prepare or reuse" >&2
    exit 2
fi
python - "$original/$name" "$name-pair.jsonl" <<'PY'
from pathlib import Path
import sys, json

from pxrd.refit.evaluate import records

p, s, q = [records(Path(sys.argv[1] + "-" + ext + ".jsonl")) for ext in ["base-pred", "scale-pred", "q"]]
if not p.keys() == s.keys() == q.keys():
    raise ValueError("unmatched transfer predictions")
with Path(sys.argv[2]).open("x") as out:
    for sid in p:
        print(json.dumps([sid, dict(P=p[sid]["mixed"], S=s[sid]["mixed"], Q=q[sid]["gated"])]), file=out)
PY
python -m pxrd.refit.catalogue_gap --audit "$folder/$setname.json" "$original/$name-scale.jsonl" \
    "$name-pair.jsonl" --workers "$workers" > "$name-audit.json"
