"""Post-hoc error groups for the pinned BANDS one-hidden tuning draw only.

Never used by prediction. Return counts without IDs, compounds or structures.
"""

import json
from collections import Counter, defaultdict
from pathlib import Path

import spglib
from pymatgen.core import Structure

from pxrd.expand import audit
from pxrd.expand.merge import reduced
from pxrd.library import get_structure
from pxrd.prototypes import adequacy, complete, reconsider
from pxrd.prototypes.check import check
from pxrd.prototypes.parent_coverage import FROZEN
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit.evaluate import records
from pxrd.refit.lineup import digest
from pxrd.refit.withhold import omit

TRUTH = "split/tune.json"
LOG = "tune-metric-miss.jsonl"
FORECAST = "bands-tune-miss/final.jsonl"
PINS = {
    TRUTH: FROZEN[TRUTH],
    LOG: FROZEN[LOG],
    FORECAST: "58335cc6ced364ff26a5a6d9ad6dcb2d154248d943c04016a5b93bb48ea78ef0",
    "bands-tune-miss/frozen.sha256": "915e5f3038f53e418dd47f31ca68fd41070eac3acf5f478bfb0ccb693f8d2406",
    "expanded.db": "d7b2aced3523277afb76153927046acc57a89335da4662380f44a59eab4c8129",
}
EXPECTED = (406, 105, 91, 76)


def system(atom):
    cell = atom.lattice.matrix, atom.frac_coords, atom.atomic_numbers
    data = spglib.get_symmetry_dataset(cell, symprec=0.1, angle_tolerance=5)
    if data is None:
        return "unknown"
    for upper, name in [
        (2, "triclinic"),
        (15, "monoclinic"),
        (74, "orthorhombic"),
        (142, "tetragonal"),
        (167, "trigonal"),
        (194, "hexagonal"),
        (230, "cubic"),
    ]:
        if data.number <= upper:
            return name
    raise ValueError("invalid space group")


def public_group(parents, reported):
    if not parents <= reported:
        return "missing_parent"
    extra = len(reported) - len(parents)
    return "add" if not extra else "swap" if extra == 1 else "remove_many"


def family(model, atom, source, parents, rows):
    if model is None:
        return public_group(parents, rows)
    if set(model["parents"]) != parents:
        return "different_parents"
    if set(model["elements"]) != source:
        return "different_elements"
    generated = Structure.from_str(model["cif"], fmt="cif")
    if reduced(generated.atomic_numbers) != reduced(atom.atomic_numbers):
        return "different_ratio"
    return "same_ratio"


def inspect(target, hidden, choice, log, atom_for):
    """One mutually exclusive first obstacle and several overlapping flags."""
    rows = frozenset(choice["original"])
    model = choice["model"]
    candidates = [set(layer["rows"]) for layer in log["levels"]]
    candidates.extend(set(group) for level in log["shortlist"] for group in level)
    if (
        len(set(target)) != len(target)
        or hidden not in target
        or hidden in rows
        or any(hidden in group for group in candidates)
        or (model and hidden in model["parents"])
    ):
        raise ValueError("invalid one-hidden comparison")
    atom = atom_for(hidden)
    source = frozenset(atom.symbol_set)
    parents = frozenset(target) - {hidden}
    groups = [frozenset(atom_for(r).symbol_set) for r in sorted(parents)]
    shared = frozenset().union(*groups)
    universe = shared | source
    label = family(model, atom, source, parents, rows)
    high = reconsider.inadequate(choice) if model else choice["dev"] > adequacy.LIMIT
    depth = 1 + len(model["parents"]) if model else len(rows)
    state = Counter(
        errors=1,
        singles=int(len(target) == 1),
        depth_correct=int(depth == len(target)),
        no_shared=int(not source & shared),
        all_shared=int(source <= shared),
        joint_pool=int(any(parents <= group for group in candidates)),
        size_limit=int(len(source) <= 4),
        high=int(high),
    )
    if label == "swap":
        (replace,) = rows - parents
        guess = frozenset(atom_for(replace).symbol_set)
        if not guess <= universe:
            raise ValueError("public alternative outside observed elements")
        state["supported"] = int(source in complete.supports(universe, groups, guess))
    return label, system(atom), state


def study(truth, logs, decisions):
    names = [f"tune-{i:05}" for i in range(1200)]
    if len(truth) != len(names) or list(logs) != names or list(decisions) != names:
        raise ValueError("wrong draw size, identifiers or sequence")
    sizes, successes, failures = Counter(), Counter(), []
    for name, target, hidden in zip(names, truth, omit(truth), strict=True):
        log, record = logs[name], decisions[name]
        validate_decisions(log, record)
        n, verdict = check((target, record, hidden, False, log))
        sizes[n] += 1
        if verdict["loose_ok"]:
            successes[n] += 1
        else:
            failures.append((target, hidden, record, log))
    if (
        sizes != {1: 600, 2: 200, 3: 200, 4: 200}
        or tuple(successes[i] for i in range(1, 5)) != EXPECTED
    ):
        raise ValueError("did not recover published BANDS tuning counts")

    def atom_for(row):
        return get_structure(audit.db, row + 1)

    by_count, groups, lattices = (defaultdict(Counter) for _ in range(3))
    for row in failures:
        label, sys, state = inspect(*row, atom_for)
        by_count[len(row[0])][label] += 1
        groups[label].update(state)
        lattices[label][sys] += 1
    if sum(g["errors"] for g in groups.values()) != 1200 - sum(EXPECTED):
        raise ValueError("errors do not sum to the registered total")
    return dict(correct=successes, errors=by_count, groups=groups, symmetry=lattices)


def main():
    if any(digest(Path(name)) != expected for name, expected in PINS.items()):
        raise ValueError("only the registered BANDS synthetic tuning data are allowed")
    audit.setup()
    try:
        report = study(
            json.loads(Path(TRUTH).read_bytes()), records(Path(LOG)), records(Path(FORECAST))
        )
    finally:
        audit.db.close()
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
