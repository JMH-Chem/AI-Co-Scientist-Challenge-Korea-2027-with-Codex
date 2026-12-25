"""Stage-wise diagnostics restricted to the frozen one-omitted synthetic tuning task.

Count how often the original row's conventional axial metric is recovered
by indexing the residual. The original cell is never supplied to indexing.
Only the original public co-phase IDs count here, not equivalent alternatives.
"""

import json
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import pxrd_rings
import spglib
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure

from pxrd.library import get_structure
from pxrd.prototypes import cells, complete, parent_coverage
from pxrd.prototypes.cubic import filter_signal
from pxrd.refit import run
from pxrd.refit.evaluate import records
from pxrd.refit.fit import Scan
from pxrd.refit.lineup import digest
from pxrd.refit.spectral import Spectrum
from pxrd.refit.strain import Conditional
from pxrd.refit.withhold import omit

FROZEN = {
    **parent_coverage.FROZEN,
    "split/tune/profiles.npz": "6244d5f52c0335ed48e5838868d67adb26e43ae5fe242826d7755c9eb008f898",
    "split/tune/samples.json": "c953daf154d79638212fff98877fa9a0c4aff99a91788fb4f5b8ea5edd5fd2e6",
    "pool-raw-tune-miss/axis.jsonl": "bab8c84a2825b867854bdffddf0b664a8553cda89b46fa25f88bda7d89a9359b",
    "axis-tune-miss/final.jsonl": "8162d1afbf082b607df142dbc799022de4f6bf3d0470b1237b8e4759a18b8c20",
    "axis-templates.json": "0c6f75ca0b6adbb6e6541dc98bf4361ceb78e5dbd7793ce954d1b2b7c87bc130",
}


def cell_found(proposed, reference, limit=0.005):
    if not len(proposed):
        return False
    return bool((np.abs(proposed[:, :2] / reference - 1).max(axis=1) <= limit).any())


def retained(options, atom, matcher):
    for candidate, direct in options:
        numbers = np.asarray(candidate.z)[candidate.motif.sites]
        if set(numbers) != set(atom.atomic_numbers):
            continue
        guess = Structure(direct, numbers, candidate.motif.frac)
        if matcher.fit(atom, guess):
            return True
    return False


def inspect(target, hidden, log, base, raw, final, elements, y, db, matcher):
    if hidden not in target or any(
        hidden in group for layer in log["shortlist"] for group in layer
    ):
        raise ValueError("omitted source in public shortlist")
    atom = get_structure(db, hidden + 1)
    info = spglib.get_symmetry_dataset(
        (atom.lattice.matrix, atom.frac_coords, atom.atomic_numbers), symprec=0.01
    )
    if info is None or not 75 <= info.number <= 194:
        return {}
    selected = base["original"]
    level = log["levels"][len(selected) - 1]
    if selected != level["rows"] or raw["original"] != selected or final["original"] != selected:
        raise ValueError("misaligned input choices")
    result = Counter(axial=1)
    if complete.choose(base, 0.60) or not complete.worthwhile(level):
        return result
    result["examined"] = 1
    parents = tuple(sorted(set(target) - {hidden}))
    symbols = {row: frozenset(get_structure(db, row + 1).symbol_set) for row in selected}
    support = frozenset(atom.symbol_set)
    jobs = {(tuple(sorted(p)), s) for p, s in complete.jobs(level, symbols, elements)}
    if (parents, support) not in jobs:
        return result
    result["parents"] = 1
    scan = (Spectrum if "alpha" in level else Scan)(y, db)
    hexagonal = info.number >= 143
    lengths = np.linalg.norm(info.std_lattice, axis=1)[[0, 2]]
    for shape in complete.profile_trials(level, log["initial"], parents):
        co = Conditional(scan, parents, shape)
        peaks, signal, noise = filter_signal(co)
        obs = cells.observations(peaks, signal, shape.width)
        if len(obs) < 4:
            continue
        result["peaks"] = 1
        metrics = pxrd_rings.index_cells(obs, hexagonal, cells.LIMIT)
        if cell_found(metrics, lengths):
            result["metric"] = 1
        if retained(cells.proposals(co, support, cells.library), atom, matcher):
            result["rerank"] = 1
    for name, entry in (("proposed", raw), ("accepted", final)):
        if entry["model"] is None or (name == "accepted" and not complete.choose(entry, 0.60)):
            continue
        model = entry["model"]
        if tuple(sorted(model["parents"])) == parents and matcher.fit(
            atom, Structure.from_str(model["cif"], fmt="cif")
        ):
            result[name] = 1
    return result


def main():
    if any(digest(Path(k)) != v for k, v in FROZEN.items()):
        raise ValueError("expected the pinned synthetic tuning experiment")
    names, elements, profiles = run.read(Path("split/tune"))
    truth = json.loads(Path("split/tune.json").read_bytes())
    if len(truth) != 1200 or names != [f"tune-{i:05}" for i in range(len(truth))]:
        raise ValueError("expected the tuning draw")
    values = [
        records(Path(file), names)
        for file in (
            "tune-metric-miss.jsonl",
            "window-tune-miss/final.jsonl",
            "pool-raw-tune-miss/axis.jsonl",
            "axis-tune-miss/final.jsonl",
        )
    ]
    cells.initialize(Path("axis-templates.json"))
    run.startup()
    matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)
    totals = defaultdict(Counter)
    for i, (sid, target, hidden) in enumerate(zip(names, truth, omit(truth), strict=True)):
        stats = inspect(
            target, hidden, *(g[sid] for g in values), elements[i], profiles[i], run.db, matcher
        )
        totals["all"].update(stats)
        totals["single" if len(target) == 1 else "mixture"].update(stats)
    print(json.dumps(totals, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
