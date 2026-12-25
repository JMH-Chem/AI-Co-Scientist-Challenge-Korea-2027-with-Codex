"""Post-score, aggregate-only anonymous geometry checks on frozen J WINDOW.

No matching key, assignment, structure or per-observation value is returned.
The predictor never calls this module. A failed check does not exclude a
match after changing the cell, its position parameters or symmetry.
"""

import argparse
import json
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
import spglib
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure

from pxrd.expand import audit
from pxrd.prototypes.alexandria import reduced
from pxrd.prototypes.report import validate
from pxrd.refit import partial
from pxrd.refit.lineup import check, digest
from pxrd.report import read

FILES = {
    "axis-templates.json": "0c6f75ca0b6adbb6e6541dc98bf4361ceb78e5dbd7793ce954d1b2b7c87bc130",
    "anrl.json": "57111dd924f608fe0498efadf4bf7fa1b87301d66ddf64bc6dff2953c7254015",
    "ordered.json": "ebe205539e7ef27860d20ef75af3ed7a163662d3698958918f83412078297e32",
}
BINDINGS = {
    "union.sha256": "4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb",
    "jwindow-results.json": "590bfc469fcaadc4ace6434e62c669fec954438cb6d4ee3c7e57d0c1991f6f7c",
    "jwindow-parts.json": "cd7291a13210cb1b7c1360a3ad96574fd0331fba12cb9f9bef269c21b0ac0961",
    "runs/jwindow.sha256": "2549012e95a37c4bd48d25882494bec80083986c2d9bcfd0a03914e0a2bec6eb",
}


def describe(cell):
    """Use only broad invariants to limit expensive anonymous match calls."""
    info = spglib.get_symmetry_dataset(
        (cell.lattice.matrix, cell.frac_coords, cell.atomic_numbers), symprec=0.01
    )
    if info is None:
        return None
    return tuple(reduced(cell.atomic_numbers)), len(info.std_types), int(info.number)


def templates(folder):
    for name, expected in FILES.items():
        path = folder / name
        if digest(path) != expected:
            raise ValueError("template inputs changed")
        for entry in read(path)["models"]:
            if entry["family"] == "axial":
                # The pure labels H, He, Li, Be encode classes, never a
                # proposed chemistry. Use the same volume per site throughout.
                numbers = np.asarray(entry["sites"], dtype=int) + 1
                lattice = np.asarray(entry["cell"]) * np.cbrt(20.0 * len(numbers))
                yield Structure(lattice, numbers, entry["frac"])


class Inventory:
    def __init__(self, motifs):
        self.cells = defaultdict(list)
        self.counts = set()
        self.formulas = set()
        self.total = self.outside = 0
        self.matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)
        for motif in motifs:
            self.total += 1
            key = describe(motif)
            if key is None or not 75 <= key[-1] <= 194:
                self.outside += 1
                continue
            self.cells[key].append(motif)
            self.counts.add(key[:2])
            self.formulas.add(key[0])

    def coverage(self, cell, key):
        result = Counter(
            phases=1,
            formula=int(key[0] in self.formulas),
            cell_size=int(key[:2] in self.counts),
            symmetry=int(key in self.cells),
            anonymous=0,
            unresolved=0,
        )
        for other in self.cells.get(key, ()):
            try:
                if self.matcher.fit_anonymous(cell, other):
                    result["anonymous"] = 1
                    result["unresolved"] = 0
                    break
            except (ValueError, ArithmeticError, RuntimeError):
                result["unresolved"] = 1
        return result


def one(task):
    files, submitted, correct = task
    refs = [partial.load(audit.ROOT, p) for p in files]
    candidates = [partial.load(partial.submitted, p) for p in submitted]
    pairs = [[partial.match(x, y) for y in candidates] for x in refs]
    n, certain, possible = partial.matching(pairs)
    if correct != (len(refs) == len(candidates) == n) or certain != possible:
        raise ValueError("changed official outcomes or ambiguous assignment")
    counts = Counter(samples=1, correct=int(correct), phases=len(files), matched=n)
    groups = defaultdict(Counter)
    for i, (ref, path) in enumerate(zip(refs, files)):
        key = describe(ref)
        if key is None or not 75 <= key[-1] <= 194:
            continue
        public = any(hit and f.startswith("cifs/union_") for hit, f in zip(pairs[i], submitted))
        if not public:
            public = bool(audit.find_matches([path])[0][0])
        counts.update(axial=1, absent=int(not public), recovered=int(not public and i in certain))
        if not public:
            status = "recovered" if i in certain else "missed"
            groups[status].update(inventory.coverage(ref, key))
    return counts, groups


def report(reference, folder, workers):
    global inventory
    if any(digest(Path(p)) != value for p, value in BINDINGS.items()):
        raise ValueError("expected the frozen J WINDOW experiment")
    check(Path("."), "jwindow", "jwindow")
    score = read(Path("jwindow-results.json"))
    stats = read(Path("jwindow-parts.json"))
    labels = read(reference / "target.json")
    root = Path("runs/jwindow")
    submitted = read(root / "predictions.json")
    validate({k: len(v) for k, v in labels.items()}, submitted, score)
    inventory = Inventory(templates(folder))
    if inventory.total != 6898:
        raise ValueError("incomplete anonymous template set")
    tasks = [(files, submitted[k], score["samples"][k]) for k, files in labels.items()]
    totals, by_status = Counter(), defaultdict(Counter)
    with Pool(workers, initializer=partial.init, initargs=(reference, root)) as pool:
        for row, groups in pool.imap_unordered(one, tasks, chunksize=8):
            totals.update(row)
            for key, values in groups.items():
                by_status[key].update(values)
    expected = stats["by_count"]["all"]
    axis = [stats["margins"]["symmetry"][k] for k in ("tetragonal", "trigonal_hexagonal")]
    if totals != Counter(
        samples=expected["samples"],
        correct=expected["correct"],
        phases=expected["reference"],
        matched=expected["matched"],
        axial=sum(r["phases"] for r in axis),
        absent=sum(r["absent"] for r in axis),
        recovered=sum(r["matched_absent"] for r in axis),
    ):
        raise ValueError("previous aggregate not reproduced")
    return dict(total=inventory.total, outside=inventory.outside, counts=totals, groups=by_status)


if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("reference", type=Path)
    cli.add_argument("folder", type=Path)
    cli.add_argument("--workers", type=int, default=1)
    args = cli.parse_args()
    print(json.dumps(report(args.reference, args.folder, args.workers), indent=2, sort_keys=True))
