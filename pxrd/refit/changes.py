"""Count changed predictions between exports without consulting any reference.

Compare unordered multisets of CIF byte digests. Equal bytes imply identical
structure files. Different bytes need not imply crystallographic mismatch.
No per-observation details or identifiers are written.
"""

import argparse
import hashlib
import itertools
import json
import re
from functools import lru_cache
from pathlib import Path


def signatures(folder):
    data = json.loads((folder / "predictions.json").read_bytes())
    if not isinstance(data, dict) or not data:
        raise ValueError("expected a nonempty list of predictions by input ID")

    @lru_cache(maxsize=None)
    def digest(filename):
        if not re.fullmatch(r"cifs/[a-zA-Z0-9_-]+\.cif", filename):
            raise ValueError("unexpected path")
        path = folder / filename
        if path.is_symlink() or not path.is_file() or not path.stat().st_size:
            raise ValueError("missing or untrusted CIF")
        return hashlib.sha256(path.read_bytes()).digest()

    result = {}
    for label, values in data.items():
        if not isinstance(values, list) or not 1 <= len(values) <= 4:
            raise ValueError("invalid phase count")
        result[label] = tuple(sorted(digest(v) for v in values))
    return result


def compare(a, b):
    if a.keys() != b.keys():
        raise ValueError("different sets of observations")
    n = sum(a[k] != b[k] for k in a)
    counts = sum(len(a[k]) != len(b[k]) for k in a)
    return dict(total=len(a), changed=n, count_changed=counts, fixed_count_changed=n - counts)


def report(files):
    if len(set(files)) < 2 or len(set(files)) != len(files):
        raise ValueError("supply distinct folders")
    data = {v: signatures(v) for v in files}
    return [
        dict(first=str(a), second=str(b), **compare(data[a], data[b]))
        for a, b in itertools.combinations(files, 2)
    ]


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folders", type=Path, nargs="+")
    args = p.parse_args()
    print(json.dumps(report(args.folders), indent=2))
