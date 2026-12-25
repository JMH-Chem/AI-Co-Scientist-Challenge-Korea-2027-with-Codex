"""Refit a single complete symmetry orbit of a frozen generated phase.

Test deletion, relabelling and filling empty orbits. Public co-phases, their
witnesses, the input element set and the number of phases are immutable.
"""

import copy
import math
from collections import Counter, defaultdict
from itertools import product

import numpy as np
import pxrd_cpu
import spglib
from pymatgen.core import Structure

from pxrd.library import SYMBOL
from pxrd.prototypes import (
    adequacy,
    color,
    complete,
    confirm,
    interstitial,
    relax,
    substitute,
    window,
)
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit.spectral import Instrument, Spectrum
from pxrd.refit.strain import Conditional

# Include fractional eighths and sixths as well as the original host search.
OFFSETS = np.unique(
    np.vstack(
        (
            interstitial.OFFSETS,
            list(product(np.arange(1, 8, 2) / 8, repeat=3)),
            list(product(np.arange(6) / 6, repeat=3)),
        )
    ),
    axis=0,
)
ADDITIONS = 24
FINALISTS = 3


def mutations(numbers, labels, elements, fixed):
    """Remove or replace one occupied orbit, preserving measured coverage."""
    if (
        numbers.ndim != 1
        or numbers.dtype != np.uint8
        or not 1 <= len(numbers) <= 64
        or np.shape(labels) != numbers.shape
        or set(numbers) | set(fixed) != set(elements)
        or not all(0 < z < len(SYMBOL) for z in elements)
    ):
        raise ValueError("invalid cell support")
    for label in sorted(set(labels)):
        mask = labels == label
        if len(set(numbers[mask])) != 1:
            raise ValueError("inconsistent orbit identities")
        kept = numbers[~mask]
        if len(kept) and set(kept) | set(fixed) == elements:
            yield "remove", kept, ~mask
        for z in sorted(elements):
            if z == numbers[mask][0]:
                continue
            updated = numbers.copy()
            updated[mask] = z
            if len(set(updated)) <= 4 and set(updated) | set(fixed) == elements:
                yield "replace", updated, np.ones_like(mask)


def insertions(atom, numbers, xyz, elements, symmetry):
    """Prioritize clearance among the vacant orbits for each possible element."""
    maximum = min(12, len(numbers) * 2, 64 - len(numbers))
    if not maximum:
        return
    seeds = np.unique(np.vstack([OFFSETS, (OFFSETS + xyz[0]) % 1]), axis=0)
    distances = atom.lattice.get_all_distances(seeds, xyz)
    cache = {}
    for z in sorted(elements):
        if len(set(numbers) | {z}) > 4:
            continue
        radii = substitute.RADIUS[numbers] + substitute.RADIUS[z]
        space = (distances / radii).min(axis=1)
        seen = set()
        used = 0
        for i in np.argsort(-space, kind="stable"):
            if space[i] < 0.58:
                break
            if i not in cache:
                cache[i] = interstitial.orbit(seeds[i], symmetry)
            sites = cache[i]
            if not 1 <= len(sites) <= maximum or sites.tobytes() in seen:
                continue
            seen.add(sites.tobytes())
            model = substitute.Model(
                np.concatenate([numbers, np.full(len(sites), z, dtype="u1")]),
                np.vstack([xyz, sites]),
                substitute.Substitution("edit-add"),
            )
            if model.plausible(atom.lattice.matrix):
                yield "add", model
                used += 1
                if used == ADDITIONS:
                    break


def candidates(atom, elements, fixed):
    numbers = np.asarray(atom.atomic_numbers, "u1")
    xyz = np.asarray(atom.frac_coords % 1.0, "<f8")
    cell = atom.lattice.matrix
    info = spglib.get_symmetry_dataset((cell, xyz, numbers), symprec=0.001)
    if info is None:
        return
    for key, z, mask in mutations(numbers, info.equivalent_atoms, elements, fixed):
        model = substitute.Model(z, xyz[mask], substitute.Substitution("edit-" + key))
        if model.plausible(cell):
            yield key, model
    symmetry = dict(rotations=info.rotations, translations=info.translations)
    yield from insertions(atom, numbers, xyz, elements, symmetry)


def shortlist(atom, co, elements, fixed, *, proposals=None):
    options = defaultdict(list)
    stats = Counter()
    if proposals is None:
        proposals = candidates(atom, elements, fixed)
    for key, model in proposals:
        stats["map" if model.motif.identifier == "fourier-map" else key] += 1
        peaks = pxrd_cpu.bragg(*model.vectors(atom.lattice.matrix), 0)
        if not len(peaks):
            continue
        score = co.gain(peaks, 0)
        if score > 0:
            top = options[key]
            top.append((score, model, peaks))
            top.sort(key=lambda v: -v[0])
            del top[FINALISTS:]
    return [entry for group in options.values() for entry in group], stats


def refinements(scan, level, options, cell, shape, old, count):
    """Pay for both the previous fit and the extra search, even after refinement."""
    inherited = old.get("penalty", 0.0) + 2 * math.log1p(count)
    if not math.isfinite(inherited) or inherited < 0:
        raise ValueError("invalid inherited penalty")
    parents = tuple(old["parents"])
    rows = (-1, *parents)
    for _, model, peaks in options:
        view = copy.copy(scan)
        view.peaks = {**scan.peaks, -1: peaks}
        fit = view.fit(rows, view.refine(rows, shape))
        if not fit.active or not complete.choose(
            dict(dev=level["dev"], model={"dev": fit.dev}), 0.2
        ):
            continue
        item = complete.encode(fit, model, cell.tolist(), parents)
        if "witness" in old:
            item["witness"] = old["witness"]
        item["penalty"] = inherited
        if window.strong(level["dev"], item["dev"], inherited):
            yield item
        improved = relax.improve(scan, item)
        if improved is not None:
            improved["penalty"] += inherited
            if window.strong(level["dev"], improved["dev"], improved["penalty"]):
                yield improved


def propose(y, elements, db, log, baseline, *, generator=None):
    validate_decisions(log, baseline)
    old = baseline["model"]
    if old is None:
        return baseline, Counter()
    atom = Structure.from_str(old["cif"], fmt="cif")
    if not atom.is_ordered or set(atom.symbol_set) != set(old["elements"]):
        raise ValueError("inconsistent generated phase")
    stats = Counter(generated=1)
    parents = tuple(old["parents"])
    level = log["levels"][len(baseline["original"]) - 1]
    symbols, fixed = color.observed(db, elements, parents)
    shape = Instrument(old["split"], old["width"])
    scan = Spectrum(y, db)
    original = confirm.setup(y, db)
    previous = confirm.indexed(original, old)
    proposals = None
    if generator is not None:
        proposals = generator(atom, symbols, fixed, original, previous)
    options, counts = shortlist(
        atom, Conditional(scan, parents, shape), symbols, fixed, proposals=proposals
    )
    stats.update(counts)
    if not options:
        return baseline, stats
    if not previous.active:
        return baseline, stats
    public = confirm.setup(y, db)
    before = confirm.incumbent(public, level)
    accepted = []
    for proposal in refinements(
        scan, level, options, atom.lattice.matrix, shape, old, counts.total()
    ):
        if tuple(proposal["parents"]) != parents or proposal.get("witness") != old.get("witness"):
            raise ValueError("public co-phases changed")
        stats["checked"] += 1
        change = window.evidence(original, confirm.setup(y, db), previous, proposal)
        if not change or change["new"] + change["penalty"] > adequacy.LIMIT:
            continue
        approval = window.evidence(public, confirm.setup(y, db), before, proposal)
        if approval:
            accepted.append((proposal, approval, change))
    if not accepted:
        return baseline, stats
    model, approval, change = min(accepted, key=lambda v: v[1]["new"] + v[1]["penalty"])
    updated = dict(baseline, model=model, confirmation=approval, replacement=change)
    base = dict(original=baseline["original"], dev=baseline["dev"], model=None)
    if adequacy.decision(log, base, updated)[0] != "added":
        raise ValueError("proposal failed final checks")
    stats["edited"] += 1
    stats["selected_" + model["identifier"].split("-")[-1]] += 1
    return updated, stats
