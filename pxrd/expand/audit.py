"""Validation-only ceiling for the frozen union. Never export individual lookup results."""

import argparse
import json
from collections import Counter
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.coverage import distinct_match
from pxrd.expand.merge import reduced
from pxrd.library import connect, expanded, get_structure

ROOT = Path("pxrd-challenge/reference")


def setup():
    global db, matcher
    db = connect()
    matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)


@lru_cache(maxsize=512)
def parse(key):
    return Structure.from_str(str(CifWriter(get_structure(db, key))), fmt="cif")


@lru_cache(maxsize=2048)
def candidates(formula):
    rows = db.execute("select id,cell,length(numbers) from systems where formula=?", (formula,))
    return [
        (key, abs(np.linalg.det(np.frombuffer(cell, "<f8").reshape(3, 3))) / (n // 4))
        for key, cell, n in rows
    ]


def find_matches(paths, priority=None):
    refs = [Structure.from_file(ROOT / name) for name in paths]
    if not all(r.is_ordered for r in refs):
        raise ValueError("expected ordered references")
    formulas = [reduced(tuple(r.atomic_numbers)) for r in refs]
    multiplicity = Counter(formulas)
    groups = []
    chem = []
    checks = 0
    for ref, key in zip(refs, formulas):
        options = candidates(key)
        chem.append(len(options) >= multiplicity[key])
        # Volume is only an evaluation shortcut for the order of the checks.
        # No threshold is applied. Different formulas have disjoint candidate sets.
        volume = ref.volume / len(ref)
        matches = []

        def rank(kv, volume=volume):
            return (0 if priority is None else priority[kv[0]], abs(kv[1] - volume))

        for candidate, _ in sorted(options, key=rank):
            checks += 1
            try:
                ok = matcher.fit(ref, parse(candidate))
            except (ValueError, ArithmeticError, RuntimeError):
                ok = False
            if ok:
                matches.append(candidate)
                # With m references of this formula, any m hits for one row are
                # sufficient: at most m-1 of those hits can be taken by other rows.
                if len(matches) == multiplicity[key]:
                    break
        groups.append(matches)
    return groups, chem, checks


def evaluate(paths):
    groups, chem, checks = find_matches(paths)
    return len(paths), Counter(
        total=1,
        composition=int(all(chem)),
        structure=int(distinct_match(groups)),
        phases=len(paths),
        present_phases=sum(map(bool, groups)),
        checks=checks,
    )


def main(workers):
    if not expanded():
        raise FileNotFoundError("expanded.db")
    stats = {k: Counter() for k in range(1, 5)}
    rows = json.loads((ROOT / "target.json").read_text()).values()
    with Pool(workers, initializer=setup) as pool:
        for k, counts in pool.imap_unordered(evaluate, rows, chunksize=4):
            stats[k].update(counts)
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--workers", type=int, default=2)
    main(p.parse_args().workers)
