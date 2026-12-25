"""Measure axial and orthorhombic candidate reach on one pinned synthetic draw."""

import json
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np
import pxrd_rings
import spglib

from pxrd.expand.precompute import init
from pxrd.library import connect, get_structure
from pxrd.prototypes import adequacy, cells, confirm, ortho, variants
from pxrd.prototypes.cubic import filter_signal
from pxrd.prototypes.geometry_audit import TRUTH
from pxrd.prototypes.parent_coverage import FROZEN
from pxrd.prototypes.reconsider import inadequate
from pxrd.refit import run
from pxrd.refit.evaluate import records
from pxrd.refit.flexible import prior
from pxrd.refit.lineup import digest
from pxrd.refit.spectral import Instrument, Spectrum
from pxrd.refit.strain import Conditional
from pxrd.refit.withhold import omit

SOURCE = "variants-tune-miss/final.jsonl"
PINNED = {
    TRUTH: FROZEN[TRUTH],
    SOURCE: "a57d3bcaca431f5b8a53fcac4fd566d9f59fffc67abb88ded5316d76bf0bcfea",
    "split/tune/samples.json": "c953daf154d79638212fff98877fa9a0c4aff99a91788fb4f5b8ea5edd5fd2e6",
    "split/tune/profiles.npz": "6244d5f52c0335ed48e5838868d67adb26e43ae5fe242826d7755c9eb008f898",
    "variants.json": "55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3",
    **cells.OTHER,
    **variants.CENTRES,
}


def composition(sites):
    return tuple(sorted(Counter(sites).values()))


def represented():
    patterns = set()
    for name in ("variants.json", *cells.OTHER, *variants.CENTRES):
        for item in json.loads(Path(name).read_bytes())["models"]:
            if item["family"] == "ortho":
                tag = "ortho"
            elif item["family"] == "axial":
                a, b = np.array(item["cell"])[:2]
                tag = (
                    "hex" if abs(a @ b) > 0.25 * np.linalg.norm(a) * np.linalg.norm(b) else "square"
                )
            else:
                continue
            patterns.add((tag, composition(item["sites"])))
    return patterns


def distance(co, tag, target, limit):
    peaks, signal, _ = filter_signal(co, limit=limit)
    obs = cells.observations(peaks, signal, co.shape.width)
    if tag == "ortho":
        found = pxrd_rings.index_ortho(obs, ortho.LIMIT)[:, :3]
    else:
        found = pxrd_rings.index_cells(obs, tag == "hex", cells.LIMIT)[:, :2]
    return float(np.min(np.max(np.abs(found / target - 1), axis=1), initial=np.inf))


def compare(left, right, cutoff):
    a, b = left <= cutoff, right <= cutoff
    if a and b:
        return "both"
    if a:
        return "only_10"
    if b:
        return "only_24"
    return "neither"


def count(cases, choices, profiles, db, patterns, diagnostic=None):
    totals = Counter()
    family = {k: Counter() for k in ("ortho", "square", "hex")}
    for target, choice, y, missing in zip(cases, choices, profiles, omit(cases), strict=True):
        if not inadequate(choice):
            continue
        totals["high"] += 1
        model = choice["model"]
        if missing not in target or missing in model["parents"]:
            raise ValueError("unexpected hidden source")
        if sorted(model["parents"]) != sorted(set(target) - {missing}):
            continue
        totals["parents"] += 1
        atom = get_structure(db, missing + 1)
        if set(atom.symbol_set) != set(model["elements"]):
            continue
        totals["elements"] += 1
        info = spglib.get_symmetry_dataset(
            (atom.lattice.matrix, atom.frac_coords, atom.atomic_numbers),
            symprec=0.1,
            angle_tolerance=5,
        )
        if info is None or not 16 <= info.number <= 194:
            continue
        axes = np.linalg.norm(info.std_lattice, axis=1)
        tag = "ortho" if info.number < 75 else "square" if info.number < 143 else "hex"
        edges = np.sort(axes) if tag == "ortho" else axes[[0, 2]]
        current = family[tag]
        current["selected"] += 1
        old = confirm.setup(y, db)
        fit = confirm.indexed(old, model)
        if not fit.active or fit.dev + prior(fit.shape) <= adequacy.LIMIT:
            continue
        current["active"] += 1
        present = (tag, composition(info.std_types)) in patterns
        current["composition"] += int(present)
        shape = Instrument(fit.shape.split, fit.shape.width, fit.shape.eta, fit.shape.alpha)
        co = Conditional(Spectrum(y, db), tuple(model["parents"]), shape)
        a, b = (distance(co, tag, edges, k) for k in (10, 24))
        for label, threshold in (("one", 0.01), ("tight", 0.002)):
            current[label + "_" + compare(a, b, threshold)] += 1
        current["reachable"] += int(present and min(a, b) <= 0.01)
        if diagnostic:
            diagnostic(co, model, tag, edges, atom, current)
    return {"totals": totals, "families": family}


def main(diagnostic=None):
    if any(digest(Path(name)) != pin for name, pin in PINNED.items()):
        raise ValueError("expected registered one-hidden synthetic tune inputs")
    init()
    truth = json.loads(Path(TRUTH).read_bytes())
    ids, _, profiles = run.read(Path("split/tune"))
    if ids != [f"tune-{i:05}" for i in range(len(truth))]:
        raise ValueError("unregistered simulation order")
    picks = records(Path(SOURCE), ids)
    with closing(connect()) as db:
        report = count(truth, (picks[k] for k in ids), profiles, db, represented(), diagnostic)
    print(json.dumps(report, sort_keys=True))


if __name__ == "__main__":
    main()
