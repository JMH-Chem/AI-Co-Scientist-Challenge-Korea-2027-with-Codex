"""Change co-phases only when witnessed by the same scan's frozen retrieval."""

import math
from collections import Counter

from pxrd.prototypes import ablation, adequacy, bands, co_phases, confirm, joint, window
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit.flexible import prior
from pxrd.refit.spectral import Instrument, Spectrum


def changed_positions(before, parents):
    """Slot zero is the generated phase, followed by the witnessed public rows."""
    if (
        not 2 <= len(before) <= 4
        or len(before) != len(set(before))
        or len(parents) + 1 != len(before)
        or len(parents) != len(set(parents))
        or min(*before, *parents) < 0
    ):
        raise ValueError("inconsistent public co-phase sets")
    changed = [j for j, row in enumerate(parents, 1) if row not in before]
    if not changed:
        raise ValueError("no new public co-phase")
    return [0, *changed]


def supported(scan, fit, before, parents):
    """Hold the instrument fixed and refit remaining amplitudes and background."""
    if not fit.active or fit.rows != (-1, *parents):
        raise ValueError("invalid trial refit")
    proof = []
    for i in changed_positions(before, parents):
        drop = ablation.measure(scan, fit, i)
        if not all(math.isfinite(drop[k]) for k in ("delta", "outside")):
            raise ValueError("invalid phase-removal evidence")
        if not ablation.supported(drop):
            return None
        proof.append(dict(position=i, **drop))
    return proof


def propose(y, db, log, elements, base, *, generator):
    validate_decisions(log, base)
    rows = tuple(base["original"])
    if base["model"] is not None or len(rows) == 1 or base["dev"] <= adequacy.LIMIT:
        return base, Counter(preserved=1)
    if len(generator) != 6:
        raise ValueError("expected the six registered families")
    stats = Counter(flagged=1)
    level = log["levels"][len(rows) - 1]
    old = confirm.setup(y, db)
    fit = confirm.incumbent(old, level)
    if fit.dev + prior(fit.shape) <= adequacy.LIMIT:
        return base, stats
    stats["reopened"] = 1
    scan = Spectrum(y, db)
    shape = Instrument(fit.shape.split, fit.shape.width, fit.shape.eta, fit.shape.alpha)
    plans = list(co_phases.plan(scan, shape, log, elements, {}, set(), changed_from=rows))
    if not plans:
        return base, stats
    if len(plans) > 3 or len({group for group, _, _ in plans}) > 2:
        raise ValueError("excess public hypotheses")
    stats["eligible"] = 1
    stats["plans"] = len(plans)

    def trials(family):
        for parents, support, witness in plans:
            stats["trials"] += 1
            for candidate in joint.profiles(scan, parents, shape, support, family):
                stats["tested"] += 1
                yield *candidate, parents, witness

    options = [entry for f in generator for entry in joint.challengers(trials(f), base)]
    if not options:
        return base, stats
    final, checks = window.propose(y, db, level, base, options, protect_window=True)
    stats.update(checks)
    label, _ = adequacy.decision(log, base, final)
    if label not in ("added", "rejected"):
        return base, stats
    model = final["model"]
    parents = tuple(model["parents"])
    if (parents, frozenset(model["elements"]), tuple(model["witness"])) not in plans:
        raise ValueError("unwitnessed reallocation")
    outside = bands.wide_check(old, fit, model, final["confirmation"])
    if outside is None:
        return base, stats
    if not math.isfinite(outside) or outside - model.get("penalty", 0) <= 40:
        raise ValueError("two intervals account for the improvement")
    stats["broad"] = 1
    revised = confirm.setup(y, db)
    proof = supported(revised, confirm.indexed(revised, model), rows, parents)
    if proof is None:
        return base, stats
    stats["added"] = 1
    stats["changed_public"] = len(proof) - 1
    return dict(final, two_bands={"confirmation": outside}, removals=proof), stats
