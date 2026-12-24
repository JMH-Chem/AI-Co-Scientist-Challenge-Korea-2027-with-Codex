"""Read only the archived second relaxations missing from the second shortlist.

The J bank is immutable. These XML files can only supply an independent shard.
"""

import argparse
import hashlib
import re
from pathlib import Path

from pxrd.lattice.acquire import iterate
from pxrd.lattice.finalpos import BASENAME, fetch, stage

LIST_SHA = "12ea435238c4df81c8ac3d15cd14ca96cd2f93ac6c55f348c37e3e1f70c50cbf"
MISSING_SHA = "af515bf65ab924799f76a9ba28d0180be35560ed07dbc2a48f850d13223996a4"


def missing(rows, wanted):
    """Require one response per registered ID, at exactly the requested stage."""
    todo = set(wanted)
    if not todo or len(todo) != len(wanted):
        raise ValueError("expected distinct IDs")
    if not all(re.fullmatch("[a-zA-Z0-9_-]{28}", k) for k in todo):
        raise ValueError("invalid entry ID")
    out = []
    for row in rows:
        k = row["entry_id"]
        if k not in wanted:
            continue
        if k not in todo:
            raise ValueError("repeated public ID")
        todo.remove(k)
        meta = row["archive"]["metadata"]
        basename = meta["mainfile"].split("/")[-1]
        if basename not in (BASENAME, BASENAME + ".xz", BASENAME + ".bz2"):
            raise ValueError("wrong relaxation step")
        if "optimade" not in meta:
            if basename != BASENAME:
                raise ValueError("expected uncompressed raw XML for recovery")
            out.append(k)
    if todo:
        raise ValueError("incomplete coordinate archive")
    return sorted(out)


def selected(folder):
    data = (folder / "second-ids.txt").read_bytes()
    if hashlib.sha256(data).hexdigest() != LIST_SHA:
        raise ValueError("unregistered second shortlist")
    ids = data.decode("ascii").splitlines()
    if len(ids) != 21384 or ids != sorted(set(ids)):
        raise ValueError("unexpected public IDs")
    keys = missing(iterate(folder / "coords"), set(ids))
    digest = hashlib.sha256("\n".join(keys).encode()).hexdigest()
    if len(keys) != 124 or digest != MISSING_SHA:
        raise ValueError("changed missing archive set")
    return keys


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("nomad", type=Path)
    p.add_argument("--fetch", action="store_true")
    args = p.parse_args()
    keys = selected(args.nomad)
    xml = args.nomad / "second-xml"
    if args.fetch:
        fetch(xml, keys)
    else:
        stage(xml, args.nomad / "transfer.npy", keys, Path("staging/nomad_extra"))
