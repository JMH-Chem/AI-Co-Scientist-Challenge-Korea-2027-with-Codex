"""Single phase replacement using leave-one-out evidence from the public fit.

Each request comes from the input-only public record. No phase-wise audit,
previous submission files, score flags or simulation references enter here.
"""

from collections import Counter
from functools import partial
from types import SimpleNamespace

import numpy as np

from pxrd.library import SYMBOL
from pxrd.prototypes import adequacy, complete, confirm, joint, variants, window
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit.curves import evidence, without
from pxrd.refit.flexible import Response, prior
from pxrd.refit.spectral import Instrument, Spectrum

TOTAL = 300.0
REST = 120.0
TINY = 1.0e-6


def libraries(path):
    return tuple(
        SimpleNamespace(proposals=partial(g.proposals, peak_limit=24), library=g.library)
        for g in variants.libraries(path)
    )


def measure(scan, fit, i):
    return evidence(scan.y, scan.counts, fit.mean, without(scan, fit, i))


def selected(fit, drops):
    if len(drops) != len(fit.rows) or not 1 <= len(drops) <= 4:
        raise ValueError("expected one removal report per submitted phase")
    if len(drops) == 1:
        return 0 if fit.dev > 1.25 * 8501 else None
    i = min(range(len(drops)), key=lambda j: drops[j]["delta"])
    weak = drops[i]
    if weak["delta"] < TOTAL or weak["outside"] < REST or fit.amplitudes[i] <= TINY:
        return i
    return None


def supported(drop):
    return drop["delta"] >= TOTAL and drop["outside"] >= REST


def fixed(y, db, rows):
    """Refit the two instrument choices at the original public cell metrics."""
    scan = confirm.setup(y, db)
    options = []
    for split in (False, True):
        h = scan.refine(rows, Response(split, 0.1), broad=True)
        options.append(scan.polish(rows, h, steps=4))
    fit = min(options, key=lambda f: f.dev + prior(f.shape))
    drops = [measure(scan, fit, i) for i in range(len(rows))]
    return fit, drops


def weakest(y, db, rows, *, record_fit=False):
    fit, drops = fixed(y, db, rows)
    index = selected(fit, drops)
    if index is None:
        return None
    drop = drops[index]
    if record_fit:
        drop = dict(
            drop, position=index, raw_dev=float(fit.dev), amplitude=float(fit.amplitudes[index])
        )
    return index, drop


def requests(db, rows, removed, elements):
    if not 0 <= removed < len(rows) or len(set(rows)) != len(rows):
        raise ValueError("unexpected phase selection")
    parents = rows[:removed] + rows[removed + 1 :]
    groups = []
    for row in rows:
        value = db.execute("select numbers from systems where id=?", (row + 1,)).fetchone()
        if value is None:
            raise ValueError("missing public candidate")
        symbols = frozenset(SYMBOL[i] for i in np.frombuffer(value[0], "<i4"))
        if not symbols or not symbols <= elements:
            raise ValueError("public candidate incompatible with input")
        groups.append(symbols)
    held = groups.pop(removed)
    return parents, complete.supports(frozenset(elements), groups, held)


def ablation(y, db, log, elements, base, *, generator, wide=False):
    validate_decisions(log, base)
    if base["model"] is not None or base["dev"] <= adequacy.LIMIT:
        return base, Counter(preserved=1)
    rows = tuple(base["original"])
    level = log["levels"][len(rows) - 1]
    old = confirm.setup(y, db)
    fit = confirm.incumbent(old, level)
    stats = Counter(flagged=1)
    if fit.dev + prior(fit.shape) <= adequacy.LIMIT:
        return base, stats
    stats["reopened"] = 1
    choice = weakest(y, db, rows, record_fit=wide)
    if choice is None:
        return base, stats
    index, drop = choice
    stats["selected"] = 1
    parents, plans = requests(db, rows, index, elements)
    scan = Spectrum(y, db)
    first = Instrument(fit.shape.split, fit.shape.width, fit.shape.eta, fit.shape.alpha)
    shapes = [first]
    if not parents:
        split, width, other = log["initial"]
        shapes.append(Instrument(not first.split, other if split == first.split else width))

    def trials(family):
        for support in plans:
            for shape in shapes:
                stats["trials"] += 1
                for candidate in joint.profiles(scan, parents, shape, support, family):
                    stats["tested"] += 1
                    yield *candidate, parents, None

    options = [cand for family in generator for cand in joint.challengers(trials(family), base)]
    if not options:
        return base, stats
    proposal, details = window.propose(y, db, level, base, options, protect_window=True)
    stats.update(details)
    label, final = adequacy.decision(log, base, proposal)
    if label == "added":
        stats["adequate"] = 1
    elif wide and label == "rejected":
        final = proposal
    else:
        return base, stats
    new = final["model"]
    if tuple(new["parents"]) != parents or frozenset(new["elements"]) not in plans:
        raise ValueError("invalid substitution in ablation")
    revised = confirm.setup(y, db)
    after = confirm.indexed(revised, new)
    if not after.active or after.rows != (-1, *parents):
        raise ValueError("expected the accepted replacement first")
    next_drop = measure(revised, after, 0)
    if not supported(next_drop):
        return base, stats
    result = dict(final, ablation={"old": drop, "new": next_drop})
    if wide:
        from pxrd.prototypes import replace

        stats["supported"] += 1
        return replace.verify(old, fit, log, base, result, label, stats)
    stats["added"] = 1
    return result, stats
