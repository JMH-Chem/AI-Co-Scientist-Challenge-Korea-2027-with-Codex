#!/usr/bin/env bash
# Run in the base catalogue directory after N has produced the frozen F fit.
# A new public download is an explicit separate step after hashing the ID list.
set -euo pipefail
part=${1:?bank, rank or fetch}
jobs=${2:-2}
root=nomad
ids="$root/second-ids.txt"
first=68f9ce452a2decbf039b6348593c97dd1dbb1526749f788416ce1a366ee23b7a
params=(--profiles afdb/af1.jsonl afdb/af1-pred.jsonl --folders nomad/p[01][0-9]00 --expected "$first")
case "$part" in
    bank)
        python -m pxrd.lattice.proxies "$root/transfer.npy" "$root/sitebank" "$root/coords" \
            "$root/proxy" "${params[@]}" --workers "$jobs"
        ;;
    rank)
        # The frozen N row numbers must resolve against the extended N database.
        (
            cd ndb
            sha256sum --check --quiet runs/nf.sha256
            python -m pxrd.lattice.second "../$root/transfer.npy" "../$root/linked.npz" \
                "../$root/sitebank/test.json" "../$ids" --model ../precision/lattice.txt \
                --proxies "../$root/proxy" --frozen f-n.jsonl f-n-pred.jsonl \
                --profiles ../afdb/af1.jsonl ../afdb/af1-pred.jsonl --folders ../nomad/p[01][0-9]00 \
                --expected "$first" --workers "$jobs"
        )
        sha256sum "$ids"
        ;;
    fetch)
        expected=${3:?SHA256 of the registered public ID list}
        printf '%s  %s\n' "$expected" "$ids" | sha256sum --check --quiet -
        python - "$root" "$ids" <<'PY'
from pathlib import Path
import sys
from pxrd.lattice.acquire import download, stage
root = Path(sys.argv[1])
ids = Path(sys.argv[2]).read_text().splitlines()
if not ids or ids != sorted(set(ids)):
    raise ValueError("nonempty sorted public IDs required")
download(root / "coords", ids, batch_size=96)
stage(root / "coords", ids, Path("pxrd-challenge/inputs"), "nomad_second")
PY
        python -m pxrd.expand.precompute --workers 1 nomad_second
        ;;
    *) exit 2;;
esac
