"""Delay collapsing cell hypotheses until after symmetry-constrained refinement.

Given the scan, public retrieval and a frozen primary selection, the
absolute residual bound is applied after independent checks on up to six
different decorated hypotheses, including witnessed alternative co-phases. WIDE expands
both initial screens and retains up to eighteen finalists.
"""

import argparse
import copy
import json
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.library import SYMBOL
from pxrd.prototypes import (
    adequacy,
    cells,
    co_phases,
    complete,
    confirm,
    decorate,
    reconsider,
    window,
)
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit import run
from pxrd.refit.fit import Scan
from pxrd.refit.flexible import prior
from pxrd.refit.select import read
from pxrd.refit.spectral import Instrument, Spectrum
from pxrd.refit.strain import Conditional

FINALISTS = 6


def requests(scan, level, log, elements):
    symbols = {}
    for row in level["rows"]:
        item = scan.db.execute("select numbers from systems where id=?", (row + 1,)).fetchone()
        if item is None:
            raise ValueError("missing public candidate")
        group = frozenset(SYMBOL[i] for i in np.frombuffer(item[0], "<i4"))
        if not group or not group <= elements:
            raise ValueError("public candidate incompatible with input")
        symbols[row] = group
    done = set()
    for parent, support in complete.jobs(level, symbols, elements):
        key = tuple(sorted(parent)), frozenset(support)
        if key not in done:
            yield *key, None
            done.add(key)
    shape = next(complete.profile_trials(level, log["initial"], ()))
    yield from co_phases.plan(scan, shape, log, elements, symbols, done)


def profiles(scan, parent, shape, support, generator=cells, *, wide=False):
    """Index one family, then refit five candidates, or twelve in WIDE."""
    co = Conditional(scan, parent, shape)
    if wide:
        options = generator.proposals(co, support, generator.library, limit=48)
    else:
        options = generator.proposals(co, support, generator.library)
    aligned = [v for model, cell in options if (v := decorate.align(co, model, cell)) is not None]
    rows = (-1, *parent)
    for _, model, cell, peaks in sorted(aligned, key=lambda a: -a[0])[: 12 if wide else 5]:
        view = copy.copy(scan)
        view.peaks = {**scan.peaks, -1: peaks}
        fit = view.fit(rows, view.refine(rows, shape))
        if fit.active:
            yield fit, model, cell


def shortlist(trials, base, *, wide=False):
    """Use one starting point per co-phase set, prototype and permutation."""
    winners = {}
    for fit, model, cell, parents, witness in trials:
        if not complete.choose(dict(base, model={"dev": fit.dev}), 0.20):
            continue
        key = tuple(sorted(parents)), model.motif.identifier, model.z
        if key not in winners or fit.dev < winners[key][0].dev:
            winners[key] = fit, model, cell, parents, witness
    return sorted(winners.values(), key=lambda a: a[0].dev)[: 18 if wide else FINALISTS]


def challengers(trials, base, *, wide=False):
    for fit, model, cell, parents, witness in shortlist(trials, base, wide=wide):
        indexed = complete.encode(fit, model, cell, parents)
        if witness is not None:
            indexed["witness"] = witness
        yield dict(base, model=indexed)


def propose(y, db, log, elements, base, *, generator=cells):
    validate_decisions(log, base)
    level = log["levels"][len(base["original"]) - 1]
    if base["model"] is not None or not complete.worthwhile(level):
        return base, Counter(preserved=int(base["model"] is not None))
    scan = (Spectrum if "alpha" in level else Scan)(y, db)
    counts = Counter(examined=1)

    def trials():
        for parents, support, witness in requests(scan, level, log, elements):
            for shape in complete.profile_trials(level, log["initial"], parents):
                counts["trials"] += 1
                for result in profiles(scan, parents, shape, support, generator):
                    yield *result, parents, witness

    finalists = list(challengers(trials(), base))
    if not finalists:
        return base, counts
    best, stats = window.propose(y, db, level, base, finalists, protect_window=True)
    label, record = adequacy.decision(log, base, best)
    counts.update(stats)
    counts[label] += 1
    if label == "added":
        counts["alternative"] += int("witness" in record["model"])
        counts["multi"] += int(len(finalists) > 1)
    return record, counts


def assert_same_support(previous, replacement):
    if (
        tuple(replacement["parents"]) != tuple(previous["parents"])
        or replacement.get("witness") != previous.get("witness")
        or set(replacement["elements"]) != set(previous["elements"])
    ):
        raise ValueError("reindexing changed the co-phases or elements")


def reindex(
    y,
    db,
    log,
    elements,
    base,
    *,
    generator,
    integrate=False,
    simultaneous=False,
    share_elements=False,
    test_bands=False,
    wide=False,
    fine=False,
):
    """Reindex generated phases in one predeclared fit range at a time.

    Re-index from the input after conditioning on the incumbent co-phases.
    Only SHARED can reconsider the element support of this phase.
    Test the resulting structure against both the original catalogue fit and
    the incumbent. No JOINT or ORTHO decisions enter this calculation.
    """
    validate_decisions(log, base)
    if wide and (not test_bands or len(generator) != 6):
        raise ValueError("WIDE requires both comparisons and six motif libraries")
    if fine and (wide or not test_bands or len(generator) != 6):
        raise ValueError("FINE requires the original BANDS search")
    if base["model"] is None or reconsider.inadequate(base) == fine:
        return base, Counter(preserved=1)
    if sum(map(bool, (share_elements, integrate, simultaneous, test_bands))) > 1:
        raise ValueError("cannot combine with other experimental checks")
    stats = Counter(flagged=1)
    model = base["model"]
    parents = tuple(model["parents"])
    support = frozenset(model["elements"])
    if not support <= elements or not 1 <= len(support) <= 4:
        raise ValueError("unexpected generated element support")
    old = confirm.setup(y, db)
    fit = confirm.indexed(old, model)
    if not fit.active or (fit.dev + prior(fit.shape) <= adequacy.LIMIT) != fine:
        return base, stats
    stats["reopened"] = 1
    supports = (support,)
    if share_elements:
        from pxrd.prototypes import shared

        supports = shared.requests(db, model, elements)
        if not supports:
            return base, stats
        stats.update(enabled=1, requests=len(supports))
    scan = Spectrum(y, db)
    shape = Instrument(fit.shape.split, fit.shape.width, fit.shape.eta, fit.shape.alpha)
    level = log["levels"][len(base["original"]) - 1]
    public = dict(original=base["original"], dev=base["dev"], model=None, trials=base["trials"])

    widths = {"wide": True} if wide else {}

    def trials():
        for group in supports:
            for family in generator:
                for option in profiles(scan, parents, shape, group, family, **widths):
                    stats["tested"] += 1
                    yield *option, parents, model.get("witness")

    finalists = list(challengers(trials(), public, **widths))
    if not finalists:
        return base, stats
    if simultaneous:
        from pxrd.prototypes import fisher

        return fisher.select(y, db, log, base, level, public, finalists, old, fit, scan, stats)
    proposal, details = window.propose(y, db, level, public, finalists, protect_window=True)
    stats.update(details)
    label, candidate = adequacy.decision(log, public, proposal)
    if test_bands:
        from pxrd.prototypes import bands

        return bands.decide(old, fit, level, log, base, proposal, label, stats, fine=fine)
    if integrate:
        from pxrd.prototypes import marginal

        # Reopen only the absolute-deviance rejection. The frozen REINDEX
        # decision, both comparison profiles and the search space stay fixed.
        if label != "rejected":
            return base, stats
        stats["over_limit"] = 1
        new = proposal["model"]
        assert_same_support(model, new)
        report = window.evidence(old, confirm.setup(y, db), fit, new)
        if report is None:
            return base, stats
        stats["relative"] = 1
        evidence = marginal.compare(old, fit, db, level, new)
        if evidence is None:
            return base, stats
        stats["replaced"] = 1
        return dict(proposal, replacement=report, marginal=evidence), stats
    if label != "added":
        return base, stats
    stats["adequate"] = 1
    new = candidate["model"]
    if share_elements:
        shared.check(model, new, supports)
    else:
        assert_same_support(model, new)
    report = window.evidence(old, confirm.setup(y, db), fit, new)
    if report is None:
        return base, stats
    stats["replaced"] = 1
    return dict(candidate, replacement=report), stats


def residual(y, db, log, elements, base, *, generator):
    """Index a residual only if the public fit fails twice.

    Retain every generated incumbent. A challenger must still have evidence
    after removing the two most favorable disjoint intervals, in addition
    to meeting the usual one-interval and absolute error tests.
    """
    validate_decisions(log, base)
    if base["model"] is not None or base["dev"] <= adequacy.LIMIT:
        return base, Counter(preserved=1)
    level = log["levels"][len(base["original"]) - 1]
    old = confirm.setup(y, db)
    fit = confirm.incumbent(old, level)
    stats = Counter(flagged=1)
    if fit.dev + prior(fit.shape) <= adequacy.LIMIT:
        return base, stats
    stats["reopened"] = 1
    scan = Spectrum(y, db)
    primary = Instrument(fit.shape.split, fit.shape.width, fit.shape.eta, fit.shape.alpha)
    plans = list(requests(scan, level, log, elements))

    def trials(family):
        for parents, support, witness in plans:
            shapes = [primary]
            if not parents:
                split, width, other = log["initial"]
                shapes.append(
                    Instrument(not primary.split, other if split == primary.split else width)
                )
            for shape in shapes:
                stats["trials"] += 1
                for option in profiles(scan, parents, shape, support, family):
                    stats["tested"] += 1
                    yield *option, parents, witness

    # Give both lattice families the same budget before coordinate refinement.
    candidates = [entry for family in generator for entry in challengers(trials(family), base)]
    if not candidates:
        return base, stats
    best, details = window.propose(y, db, level, base, candidates, protect_window=True)
    stats.update(details)
    label, candidate = adequacy.decision(log, base, best)
    if label != "added":
        return base, stats
    stats["adequate"] = 1
    report = window.evidence(old, confirm.setup(y, db), fit, candidate["model"], spread=True)
    if report is None:
        return base, stats
    stats["added"] = 1
    return dict(candidate, two_windows=report), stats


def worker(i):
    sid = ids[i]
    if sid in preserve:
        return sid, frozen[sid], Counter(public_changed=1)
    return sid, *solver(data[i], run.db, logs[sid], elements[i], frozen[sid], generator=family)


def main(args):
    global ids, elements, data, logs, frozen, family, solver, preserve
    ids, elements, data = run.read(args.inputs)
    logs = read(args.fits)
    frozen = read(args.window)
    if not ids or set(ids) != logs.keys() or set(ids) != frozen.keys():
        raise ValueError("unmatched observations")
    solver = propose
    preserve = set()
    public_trial = (
        args.inclined
        or args.replace
        or args.tilt
        or args.isotropic
        or args.witness
        or args.triclinic
    )
    public_trial = public_trial or args.supported or args.excess
    if args.public is not None and not public_trial:
        raise ValueError("the public fallback check is specific to public replacement trials")
    if public_trial:
        from functools import partial

        from pxrd.prototypes import ablation, replace

        if args.public is not None:
            preserve = replace.protected(frozen, read(args.public))
        if args.inclined:
            from pxrd.prototypes import mono, mono_sources

            family = mono.independent(args.library, args.inclined, mono_sources.INCLINED)
        elif args.tilt:
            from pxrd.prototypes import mono

            mono.initialize(args.library)
            family = (mono,)
        elif args.supported or args.excess:
            from pxrd.prototypes import mono

            rect, extra, catalogue, sloped = args.supported or args.excess
            mono.initialize(sloped)
            family = (*replace.libraries(args.library, rect, extra, catalogue), mono)
        elif args.triclinic:
            from pxrd.prototypes import triclinic

            triclinic.initialize(args.library)
            family = (triclinic,)
        elif args.isotropic:
            from pxrd.prototypes import isotropic

            isotropic.initialize(args.library)
            family = (isotropic,)
        else:
            family = replace.libraries(args.library, *(args.replace or args.witness))
        if args.supported or args.excess:
            from pxrd.prototypes import supported

            solver = partial(supported.propose, local=bool(args.excess))
        elif args.witness:
            from pxrd.prototypes import witness

            solver = witness.propose
        else:
            solver = partial(ablation.ablation, wide=True)
    elif args.centering:
        from pxrd.prototypes import centering, ortho, variants

        rect, extra = args.centering
        ortho.initialize(rect)
        family = centering.libraries((ortho, variants.libraries(extra)[1]))
        solver = reindex
    elif (
        args.wide
        or args.bands
        or args.fine
        or args.root
        or args.fisher
        or args.overlap
        or args.prefit
        or args.shared
    ):
        from functools import partial

        from pxrd.prototypes import ortho, variants

        if args.bands or args.wide or args.fine:
            rect, extra, catalogue = args.bands or args.wide or args.fine
        else:
            rect, extra = args.root or args.fisher or args.overlap or args.prefit or args.shared
        cells.initialize(args.library)
        ortho.initialize(rect)
        family = (cells, ortho, *variants.libraries(extra))
        if args.bands or args.wide or args.fine:
            from pxrd.prototypes import wyckoff

            family = (*family, *wyckoff.libraries(catalogue, wyckoff.DIGEST))
        if args.root:
            family = variants.square_root(family)
        if args.overlap:
            from pxrd.prototypes import overlap

            family = overlap.libraries(family)
        elif args.prefit:
            from pxrd.prototypes import prefit

            family = prefit.libraries(family)
        solver = partial(
            reindex,
            simultaneous=bool(args.fisher),
            share_elements=bool(args.shared),
            test_bands=bool(args.bands or args.wide or args.fine),
            fine=bool(args.fine),
            wide=bool(args.wide),
        )
    elif args.ablation:
        from pxrd.prototypes import ablation

        family = ablation.libraries(args.library)
        solver = ablation.ablation
    elif args.mono:
        from pxrd.prototypes import mono

        mono.initialize(args.library)
        family = (mono,)
        solver = reindex
    elif args.partitions:
        from pxrd.prototypes import partitions

        family = partitions.libraries(args.library, partitions.DIGEST)
        solver = reindex
    elif args.symprec:
        from functools import partial

        from pxrd.prototypes import symprec

        family = symprec.libraries(args.library, symprec.DIGEST)
        solver = partial(reindex, test_bands=True)
    elif args.wyckoff:
        from pxrd.prototypes import wyckoff

        family = wyckoff.libraries(args.library, wyckoff.DIGEST)
        solver = reindex
    elif args.variants:
        from pxrd.prototypes import variants

        family = variants.libraries(args.library)
        solver = reindex
    elif args.reindex or args.residual or args.marginal:
        from pxrd.prototypes import ortho

        cells.initialize(args.library)
        ortho.initialize(args.reindex or args.residual or args.marginal)
        family = (cells, ortho)
        if args.marginal:
            from functools import partial

            solver = partial(reindex, integrate=True)
        else:
            solver = reindex if args.reindex else residual
    else:
        if args.ortho:
            from pxrd.prototypes import ortho

            family = ortho
        else:
            family = cells
        family.initialize(args.library)
    total = Counter()
    start = time.monotonic()
    with args.output.open("x") as out, Pool(args.workers, initializer=run.startup) as pool:
        for j, (sid, record, stats) in enumerate(pool.imap(worker, range(len(ids))), 1):
            print(json.dumps([sid, record], allow_nan=False, separators=(",", ":")), file=out)
            total.update(stats)
            if j in [1, 10, len(ids)] or j % 100 == 0:
                out.flush()
                print(j, dict(total), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    for name in ("inputs", "fits", "window", "library", "output"):
        p.add_argument(name, type=Path)
    p.add_argument("--workers", type=int, default=1)
    metrics = p.add_mutually_exclusive_group()
    metrics.add_argument(
        "--root", type=Path, nargs=2, metavar=("ORTHO", "EXTRA"), help="signed square root screen"
    )
    metrics.add_argument(
        "--fisher", type=Path, nargs=2, metavar=("ORTHO", "EXTRA"), help="joint refinement"
    )
    metrics.add_argument(
        "--overlap", type=Path, nargs=2, metavar=("ORTHO", "EXTRA"), help="full-grid screening"
    )
    metrics.add_argument(
        "--prefit", type=Path, nargs=2, metavar=("ORTHO", "EXTRA"), help="rank by brief relaxation"
    )
    metrics.add_argument(
        "--shared", type=Path, nargs=2, metavar=("ORTHO", "EXTRA"), help="vary shared elements"
    )
    metrics.add_argument(
        "--centering", type=Path, nargs=2, metavar=("ORTHO", "EXTRA"), help="centered cells"
    )
    metrics.add_argument(
        "--bands",
        type=Path,
        nargs=3,
        metavar=("ORTHO", "EXTRA", "WYCKOFF"),
        help="exclude two bands",
    )
    metrics.add_argument(
        "--symprec", action="store_true", help="test symmetry-restored templates against BANDS"
    )
    metrics.add_argument(
        "--fine",
        type=Path,
        nargs=3,
        metavar=("ORTHO", "EXTRA", "WYCKOFF"),
        help="reindex BANDS generated phases only if both baseline fits meet the ceiling",
    )
    metrics.add_argument(
        "--wide",
        type=Path,
        nargs=3,
        metavar=("ORTHO", "EXTRA", "WYCKOFF"),
        help="retain 48, 12 and 18 candidates at successive BANDS screens",
    )
    metrics.add_argument(
        "--replace",
        type=Path,
        nargs=3,
        metavar=("ORTHO", "EXTRA", "WYCKOFF"),
        help="require broad support when replacing a public component",
    )
    metrics.add_argument(
        "--inclined",
        type=Path,
        metavar="LIBRARY",
        help="screen a second monoclinic library independently for public replacements",
    )
    metrics.add_argument(
        "--tilt", action="store_true", help="test a monoclinic phase in a public-only mixture"
    )
    metrics.add_argument(
        "--triclinic", action="store_true", help="test a scaled triclinic cell in a public fit"
    )
    metrics.add_argument(
        "--isotropic", action="store_true", help="test a cubic phase in a public-only mixture"
    )
    metrics.add_argument(
        "--excess",
        type=Path,
        nargs=4,
        metavar=("ORTHO", "EXTRA", "WYCKOFF", "MONO"),
        help="look for local residual peaks below the public refit ceiling",
    )
    metrics.add_argument(
        "--supported",
        type=Path,
        nargs=4,
        metavar=("ORTHO", "EXTRA", "WYCKOFF", "MONO"),
        help="reconsider one supported public parent while preserving all the others",
    )
    metrics.add_argument(
        "--witness",
        type=Path,
        nargs=3,
        metavar=("ORTHO", "EXTRA", "WYCKOFF"),
        help="allow new public co-phases witnessed by the same observation",
    )
    p.add_argument("--public", type=Path, help="preserve differing FB choices")
    metrics.add_argument("--ablation", action="store_true", help="replace a weak public component")
    metrics.add_argument("--ortho", action="store_true", help="use only orthorhombic metrics")
    metrics.add_argument("--reindex", type=Path, metavar="ORTHO_LIBRARY", help="revisit RECONSIDER")
    metrics.add_argument(
        "--mono", action="store_true", help="index monoclinic cells after VARIANTS"
    )
    metrics.add_argument(
        "--wyckoff", action="store_true", help="search catalogue Wyckoff geometries"
    )
    metrics.add_argument(
        "--partitions", action="store_true", help="regroup occupied symmetry orbits"
    )
    metrics.add_argument("--variants", action="store_true", help="search additional geometries")
    metrics.add_argument(
        "--residual", type=Path, metavar="ORTHO_LIBRARY", help="check the public fit"
    )
    metrics.add_argument(
        "--marginal", type=Path, metavar="ORTHO_LIBRARY", help="integrate peak uncertainty"
    )
    main(p.parse_args())
