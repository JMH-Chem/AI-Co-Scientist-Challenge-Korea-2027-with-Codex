"""Leave-one-out evidence can survive a wrong, but partly similar public structure."""

import math
from collections import Counter

from pxrd.prototypes import ablation, adequacy, bands, confirm, joint, window
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit.flexible import prior
from pxrd.refit.spectral import Instrument, Spectrum


def all_supported(fit, drops, *, original):
    """Check every component, including the non-replaced public parents."""
    n = len(fit.rows)
    if not 1 <= n <= 4 or len(fit.amplitudes) != n or len(drops) != n:
        raise ValueError("expected one support check per phase")
    if not all(
        math.isfinite(v)
        for v in [fit.dev, *fit.amplitudes, *(d[k] for d in drops for k in ("delta", "outside"))]
    ):
        raise ValueError("non-finite removal evidence")
    if original and ablation.selected(fit, drops) is not None:
        return False
    return (
        fit.active
        and min(fit.amplitudes) > ablation.TINY
        and all(ablation.supported(d) for d in drops)
    )


def requests(db, rows, elements):
    """Use every single-slot deletion, without changing any of the other rows."""
    if not 1 <= len(rows) <= 4 or min(rows) < 0 or len(set(rows)) != len(rows):
        raise ValueError("invalid public parents")
    return {
        (parents, frozenset(support)): i
        for i in range(len(rows))
        for parents, supports in (ablation.requests(db, rows, i, elements),)
        for support in supports
    }


def propose(y, db, log, elements, base, *, generator, local=False):
    validate_decisions(log, base)
    if len(generator) != 7:
        raise ValueError("expected six REPLACE families and one TILT family")
    if base["model"] is not None or (not local and base["dev"] <= adequacy.LIMIT):
        return base, Counter(preserved=1)
    rows = tuple(base["original"])
    stats = Counter(flagged=1)
    level = log["levels"][len(rows) - 1]
    old = confirm.setup(y, db)
    fit = confirm.incumbent(old, level)
    original_cost = fit.dev + prior(fit.shape)
    if local:
        from pxrd.prototypes import excess

        if min(base["dev"], original_cost) > adequacy.LIMIT:
            return base, stats
        stats["scanned"] = 1
        peaks = excess.separate(excess.crossings(old.y, fit.mean, old.counts))
        stats["intervals"] = len(peaks)
        stats["three_or_more" if len(peaks) >= 3 else f"peaks_{len(peaks)}"] = 1
        if len(peaks) < 3:
            return base, stats
    elif original_cost <= adequacy.LIMIT:
        return base, stats
    stats["reopened"] = 1
    fixed, before = ablation.fixed(y, db, rows)
    if fixed.rows != rows:
        raise ValueError("changed fixed public rows")
    if not local and not all_supported(fixed, before, original=True):
        return base, stats
    stats["eligible"] = 1
    plans = requests(db, rows, elements)
    stats["plans"] = len(plans)
    scan = Spectrum(y, db)
    shape = Instrument(fit.shape.split, fit.shape.width, fit.shape.eta, fit.shape.alpha)
    shapes = [shape]
    if len(rows) == 1:
        split, width, other = log["initial"]
        shapes.append(Instrument(not shape.split, other if split == shape.split else width))

    def trials(family):
        for parents, support in plans:
            for instrument in shapes:
                stats["trials"] += 1
                for trial in joint.profiles(scan, parents, instrument, support, family):
                    stats["tested"] += 1
                    yield *trial, parents, None

    options = [entry for f in generator for entry in joint.challengers(trials(f), base)]
    if not options:
        return base, stats
    final, checks = window.propose(y, db, level, base, options, protect_window=True)
    stats.update(checks)
    decision, _ = adequacy.decision(log, base, final)
    if decision != "added":
        return base, stats
    stats["adequate"] = 1
    model = final["model"]
    parents = tuple(model["parents"])
    key = (parents, frozenset(model["elements"]))
    if "witness" in model or key not in plans:
        raise ValueError("invalid public parents or proposed elements")
    outside = bands.wide_check(old, fit, model, final["confirmation"])
    if outside is None:
        return base, stats
    if not math.isfinite(outside) or outside - final["confirmation"]["penalty"] <= 40:
        raise ValueError("insufficient broad support")
    stats["broad"] = 1
    revised = confirm.setup(y, db)
    new = confirm.indexed(revised, model)
    if new.rows != (-1, *parents):
        raise ValueError("changed reindexed rows")
    after = [ablation.measure(revised, new, i) for i in range(len(rows))]
    if not all_supported(new, after, original=False):
        return base, stats
    stats["added"] = 1
    proof = dict(
        position=plans[key],
        raw_dev=float(fixed.dev),
        original_amplitudes=list(map(float, fixed.amplitudes)),
        new_amplitudes=list(map(float, new.amplitudes)),
        before=before,
        after=after,
    )
    if local:
        if final["confirmation"]["old"] != original_cost:
            raise ValueError("public response changed after the residual scan")
        record = dict(
            final, two_bands=dict(confirmation=outside), excess=dict(proof, intervals=peaks)
        )
        return record, stats
    return dict(final, two_bands=dict(confirmation=outside), supported=proof), stats
