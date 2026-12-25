"""Propose one change to the set of elements shared with retained phases."""

import numpy as np

from pxrd.library import SYMBOL


def order(group):
    return tuple(sorted(SYMBOL.index(s) for s in group))


def alternatives(elements, held, current):
    """Keep every required element and change one shared membership or pair."""
    elements, held, current = map(frozenset, (elements, held, current))
    if elements != held | current or not elements <= set(SYMBOL[1:]) or not 1 <= len(current) <= 4:
        raise ValueError("expected complete coverage by co-phases and one indexed structure")
    common, unused = held & current, held - current
    options = {current - {x} for x in common}
    options.update(current | {y} for y in unused)
    options.update((current - {x}) | {y} for x in common for y in unused)
    return tuple(sorted((v for v in options if 1 <= len(v) <= 4), key=order))


def requests(db, model, elements):
    rows = model["parents"]
    if len(rows) > 3 or len(set(rows)) != len(rows) or any(i < 0 for i in rows):
        raise ValueError("unexpected public co-phases")
    held = set()
    for i in rows:
        value = db.execute("select numbers from systems where id=?", (int(i) + 1,)).fetchone()
        if value is None:
            raise ValueError("missing public co-phase")
        numbers = np.frombuffer(value[0], "<i4")
        if not len(numbers) or numbers.min() < 1 or numbers.max() >= len(SYMBOL):
            raise ValueError("invalid atomic number")
        held.update(SYMBOL[z] for z in numbers)
    return alternatives(elements, held, model["elements"])


def check(previous, replacement, allowed):
    support = frozenset(replacement["elements"])
    if (
        tuple(replacement["parents"]) != tuple(previous["parents"])
        or replacement.get("witness") != previous.get("witness")
        or support not in allowed
        or support == frozenset(previous["elements"])
    ):
        raise ValueError("changed co-phases or unregistered shared elements")
