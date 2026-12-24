"""Post-score, aggregate diagnostics for incomplete mixtures.

Require an existing official score and a frozen submission. Compute the
maximum number of distinct phase matches even for incorrect phase counts.
Keep ambiguity explicit. Do not write any per-sample or phase identifiers.
"""

import argparse
import itertools
import json
import re
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import spglib
from pymatgen.core import Structure

from pxrd.expand import audit
from pxrd.prototypes.report import validate
from pxrd.refit.lineup import check
from pxrd.report import read


def matching(matrix):
    """Return maximum cardinality and certain/possible matched row indices."""
    values = np.asarray(matrix, bool)
    if values.ndim != 2 or any(not 1 <= k <= 4 for k in values.shape):
        raise ValueError("expected between one and four references and predictions")
    n, m = values.shape
    options = []
    for cols in itertools.permutations(range(max(n, m)), n):
        covered = {i for i, j in enumerate(cols) if j < m and values[i, j]}
        options.append(covered)
    count = max(map(len, options))
    optimal = [o for o in options if len(o) == count]
    return count, set.intersection(*optimal), set.union(*optimal)


def strata(cell):
    """Broad marginal bins only. Do not output chemical formulae or groups."""
    size = len(cell)
    count = len(cell.symbol_set)
    lattice = (cell.lattice.matrix, cell.frac_coords, cell.atomic_numbers)
    try:
        sg = spglib.get_symmetry_dataset(lattice, symprec=0.01)
    except (ValueError, RuntimeError, ArithmeticError):
        sg = None
    number = sg.number if sg is not None else 0
    group = (
        "unknown"
        if number == 0
        else "triclinic_monoclinic"
        if number <= 15
        else "orthorhombic"
        if number <= 74
        else "tetragonal"
        if number <= 142
        else "trigonal_hexagonal"
        if number <= 194
        else "cubic"
    )
    return {
        "elements": "1-2" if count <= 2 else str(count) if count <= 4 else "5+",
        "sites": "1-8" if size <= 8 else "9-24" if size <= 24 else "25-48" if size <= 48 else "49+",
        "symmetry": group,
    }


def init(reference, export):
    global submitted
    submitted = export.resolve(strict=True)
    audit.ROOT = reference.resolve(strict=True)
    audit.setup()


def load(root, file):
    path = (root / file).resolve(strict=True)
    if not path.is_relative_to(root) or path.suffix.lower() != ".cif" or not path.is_file():
        raise ValueError("invalid path to a structure")
    return Structure.from_file(path)


def match(ref, predicted):
    try:
        return audit.matcher.fit(ref, predicted)
    except (ValueError, ArithmeticError, RuntimeError):
        return False


def one(job):
    paths, files, valid = job
    refs = [load(audit.ROOT, path) for path in paths]
    preds = [load(submitted, path) for path in files]
    matrix = [[match(cell, other) for other in preds] for cell in refs]
    count, certain, possible = matching(matrix)
    n, m = len(refs), len(preds)
    if valid != (count == n == m):
        raise ValueError("phase assignment differs from the already frozen official score")
    available = []
    for i, target in enumerate(paths):
        # A tested, matching public row witnesses its availability directly.
        # Generated structures must be checked separately against the catalogue.
        public = any(hit and Path(f).name.startswith("union_") for hit, f in zip(matrix[i], files))
        if not public:
            groups, _, _ = audit.find_matches([target])
            public = bool(groups[0])
        available.append(public)
    summary = Counter(
        samples=1,
        correct=int(valid),
        reference=n,
        submitted=m,
        matched=count,
        missed=n - count,
        extra=m - count,
        ambiguous=len(possible - certain),
        in_db=sum(available),
    )
    if not valid:
        summary["missed_" + str(n - count)] += 1
    groups = defaultdict(Counter)
    for i, cell in enumerate(refs):
        row = Counter(
            phases=1,
            in_db=int(available[i]),
            absent=int(not available[i]),
            matched=int(i in certain),
            ambiguous=int(i in possible - certain),
            matched_absent=int(i in certain and not available[i]),
        )
        for feature, category in strata(cell).items():
            groups[feature, category].update(row)
    return n, summary, groups


def report(reference, name, workers, stem=None):
    if not all(re.fullmatch("[a-zA-Z0-9_-]+", v) for v in (name, stem or name)):
        raise ValueError("invalid submission or manifest name")
    export = Path("runs") / name
    check(Path("."), stem or name, name)
    labels = read(reference / "target.json")
    submission = read(export / "predictions.json")
    score = read(Path(name + "-results.json"))
    validate({key: len(x) for key, x in labels.items()}, submission, score)
    tasks = [(files, submission[k], score["samples"][k]) for k, files in labels.items()]
    by_count = {str(k): Counter() for k in (1, 2, 3, 4, "all")}
    margins = defaultdict(lambda: defaultdict(Counter))
    with Pool(workers, initializer=init, initargs=(reference, export)) as pool:
        for n, summary, groups in pool.imap_unordered(one, tasks, chunksize=4):
            by_count[str(n)].update(summary)
            by_count["all"].update(summary)
            for (feature, category), row in groups.items():
                margins[feature][category].update(row)
    all_rows = by_count["all"]
    if all_rows["correct"] != score["correct"] or all_rows["reference"] != 3999:
        raise ValueError("incomplete aggregate")
    for groups in margins.values():
        if sum(row["phases"] for row in groups.values()) != all_rows["reference"]:
            raise ValueError("strata do not reconcile")
    return {"by_count": by_count, "margins": margins}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("reference", type=Path)
    parser.add_argument("submission")
    parser.add_argument("--manifest-stem")
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    print(
        json.dumps(
            report(args.reference, args.submission, args.workers, args.manifest_stem),
            sort_keys=True,
            indent=2,
        )
    )
