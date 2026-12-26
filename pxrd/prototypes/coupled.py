"""Change two symmetry orbits together, retaining the previous phase count."""

import numpy as np

from pxrd.prototypes import bands, confirm, edit, occupation


def proposals(atom, symbols, fixed, _scan, _fit):
    for key, matrix, model in occupation.generate(atom, symbols, fixed, methods=("pair",)):
        if key != "pair" or not np.array_equal(matrix, atom.lattice.matrix):
            raise ValueError("coupled edits require two site changes on the input lattice")
        yield key, model


def verify(y, db, log, original, entry):
    """Check the winning model against both baselines beyond two intervals."""
    old, new = original["model"], entry["model"]
    if (
        old is None
        or new is None
        or tuple(old["parents"]) != tuple(new["parents"])
        or old.get("witness") != new.get("witness")
        or entry["original"] != original["original"]
        or entry["dev"] != original["dev"]
        or entry["replacement"]["new"] != entry["confirmation"]["new"]
    ):
        raise ValueError("inconsistent coupled challenger")
    existing = confirm.setup(y, db)
    previous = confirm.indexed(existing, old)
    remain = bands.wide_check(existing, previous, new, entry["replacement"])
    if remain is None:
        return None
    public = confirm.setup(y, db)
    before = confirm.incumbent(public, log["levels"][len(original["original"]) - 1])
    approval = bands.wide_check(public, before, new, entry["confirmation"])
    if approval is None:
        return None
    return dict(entry, two_bands=dict(confirmation=approval, replacement=remain))


def propose(y, elements, db, log, baseline):
    winner, stats = edit.propose(y, elements, db, log, baseline, generator=proposals)
    if winner is baseline:
        return baseline, stats
    if stats["selected_pair"] != 1 or stats["edited"] != 1:
        raise ValueError("unexpected kind of occupancy change")
    update = verify(y, db, log, baseline, winner)
    if update is None:
        stats["rejected_bands"] += 1
        return baseline, stats
    stats["replaced"] += 1
    return update, stats
