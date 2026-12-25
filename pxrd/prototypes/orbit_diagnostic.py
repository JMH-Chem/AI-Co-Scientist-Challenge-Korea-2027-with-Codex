"""Can a single edit to cell contents reach a missing composition?

Aggregate-only diagnostic for the locked RECONSIDER one-omitted tuning set.
Neither observation identifiers, elements nor lattice parameters are returned.
"""

import hashlib
import json
import math
from collections import Counter
from pathlib import Path

import spglib
from pymatgen.core import Structure

from pxrd.expand import audit
from pxrd.prototypes.parent_coverage import FROZEN
from pxrd.prototypes.reconsider import inadequate
from pxrd.refit.evaluate import equivalent, records
from pxrd.refit.withhold import omit

CONTROL = "reconsider-tune-miss/final.jsonl"
EXPECTED = "4e5bdaa973fdf19d075e8afb3eb724668eae4edaad81643efc1d3057ea32ee5e"


def ratio(values):
    counts = Counter(values)
    if not counts or min(counts.values()) < 0:
        raise ValueError("expected nonempty cell contents")
    divisor = math.gcd(*counts.values())
    return tuple(sorted((z, n // divisor) for z, n in counts.items()))


def possible(original, groups, target, available):
    """Optimistic independent tests. Insertion ignores geometric feasibility."""
    goal = ratio(target)
    if ratio(original) == goal:
        return Counter(same_composition=1)
    if len(original) != len(groups) or not set(original) | set(target) <= set(available):
        raise ValueError("unexpected cells")
    deletion = relabel = False
    for label in sorted(set(groups)):
        inside = [z for z, g in zip(original, groups, strict=True) if g == label]
        outside = [z for z, g in zip(original, groups, strict=True) if g != label]
        if len(set(inside)) != 1:
            raise ValueError("mixed orbit")
        deletion |= bool(outside and ratio(outside) == goal)
        relabel |= any(
            ratio(outside + [z] * len(inside)) == goal for z in available if z != inside[0]
        )
    insertion = any(
        ratio([*original, *([z] * size)]) == goal
        for z in available
        for size in range(1, min(12, len(original) * 2, 64 - len(original)) + 1)
    )
    return Counter(
        replace=int(relabel),
        remove=int(deletion),
        add=int(insertion),
        any=int(relabel or deletion or insertion),
    )


def main():
    for file, expected in {**FROZEN, CONTROL: EXPECTED}.items():
        if hashlib.sha256(Path(file).read_bytes()).hexdigest() != expected:
            raise ValueError("only the registered one-omitted tuning panel is permitted")
    audit.setup()
    truth = json.loads(Path("split/tune.json").read_bytes())
    names = [f"tune-{i:05}" for i in range(len(truth))]
    choices = records(Path(CONTROL), names)
    stats = {"all": Counter(), "flagged": Counter(), "other": Counter()}
    for key, target, hidden in zip(names, truth, omit(truth), strict=True):
        record = choices[key]
        model = record["model"]
        if not model:
            continue
        if hidden in model["parents"] or hidden not in target:
            raise ValueError("hidden structure was used")
        group = "flagged" if inadequate(record) else "other"
        row = Counter(generated=1)
        others = [r for r in target if r != hidden]
        if len(others) == len(model["parents"]):
            row["same_depth"] += 1
            if not others or equivalent(others)(tuple(model["parents"])):
                row["parents_match"] += 1
                expected = audit.parse(hidden + 1)
                trial = Structure.from_str(model["cif"], fmt="cif")
                if audit.matcher.fit(expected, trial):
                    row["match"] += 1
                else:
                    row["miss"] += 1
                    symmetry = spglib.get_symmetry_dataset(
                        (trial.lattice.matrix, trial.frac_coords, trial.atomic_numbers),
                        symprec=0.001,
                    )
                    if symmetry is None:
                        raise ValueError("cannot count symmetry orbits")
                    allowed = set().union(*(set(audit.parse(r + 1).atomic_numbers) for r in target))
                    row.update(
                        possible(
                            trial.atomic_numbers,
                            symmetry.equivalent_atoms,
                            expected.atomic_numbers,
                            allowed,
                        )
                    )
        stats[group].update(row)
        stats["all"].update(row)
    print(json.dumps(stats, sort_keys=True, indent=2))


if __name__ == "__main__":
    main()
