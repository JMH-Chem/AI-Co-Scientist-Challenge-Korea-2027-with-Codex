"""Post-hoc validation diagnostic only. Emit aggregate counts, never candidate IDs."""

import json
from collections import Counter, defaultdict
from functools import lru_cache
from pathlib import Path

import numpy as np
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.library import connect, get_structure


def formula(nums):
    counts = Counter(nums)
    divisor = int(np.gcd.reduce(list(counts.values())))
    return tuple(sorted((int(k), v // divisor) for k, v in counts.items()))


def distinct_match(rows):
    """Can each phase be assigned a different structure? At most four phases."""
    rows = sorted(rows, key=len)

    def assign(i, used):
        if i == len(rows):
            return True
        return any(assign(i + 1, used | {key}) for key in rows[i] if key not in used)

    return assign(0, set())


def audit():
    db = connect()
    available = set(np.load("index.npz")["keys"].tolist())
    groups = defaultdict(list)
    for key, numbers in db.execute("select id,numbers from systems"):
        if key in available:
            groups[formula(np.frombuffer(numbers, "<i4"))].append(key)
    matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)

    @lru_cache(maxsize=256)
    def roundtrip(key):
        return Structure.from_str(str(CifWriter(get_structure(db, key))), fmt="cif")

    def present(ref, key):
        try:
            return matcher.fit(ref, roundtrip(key))
        except (ValueError, ArithmeticError, RuntimeError):
            return False

    root = Path("pxrd-challenge/reference")
    rows = json.loads((root / "target.json").read_text()).values()
    stats = {k: Counter() for k in range(1, 5)}
    for paths in rows:
        group = stats[len(paths)]
        group["total"] += 1
        candidates, hits = [], []
        for name in paths:
            ref = Structure.from_file(root / name)
            if not ref.is_ordered:
                raise ValueError("The integer formula screen requires ordered structures")
            same = groups[formula(ref.atomic_numbers)]
            candidates.append(same)
            hits.append([k for k in same if present(ref, k)])
        group["composition"] += int(distinct_match(candidates))
        group["structure"] += int(distinct_match(hits))
        group["present_phases"] += sum(bool(hit) for hit in hits)
        group["phases"] += len(paths)
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    audit()
