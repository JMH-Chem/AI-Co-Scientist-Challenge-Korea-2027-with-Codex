"""Make paired weak-phase exposures on public J structures only.

Previous public row lists are used solely for excluding reduced formulae.
Neither a challenge observation nor a scored sample is an input. Each target
occurs at four heights in two contexts, with one shared-context blank.
"""

import argparse
import hashlib
import json
from collections import Counter
from contextlib import closing
from dataclasses import dataclass
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.interpolate import CubicSpline

from pxrd.common import WAVELENGTH
from pxrd.expand import layer
from pxrd.expand.merge import reduced
from pxrd.expand.sparse import INDEX
from pxrd.library import ATOMIC_SCATTERING_PARAMS, SYMBOL, connect
from pxrd.refit import independent, novelty, transfer
from pxrd.search.manifest import partition, prototype

SEED = 20721109
N = 80
HEIGHTS = (1, 3, 10, 30)
CONTEXTS = ("shared", "unique")
CONDITIONS = (("shared", 0), *((c, h) for c in CONTEXTS for h in HEIGHTS))
SIZE = N * len(CONDITIONS)
PRIOR = "42f84942c1aeb9a5adf47b92ef720de6bd5390291cbebdecfc6286c51adf73ab"
X = "9d7c8aedeb718d8b91ddfea83f8eb4744f9f26845b500509bbbcf0992b40441f"
CAP = 12


@dataclass(frozen=True)
class Row:
    index: int
    elements: frozenset
    group: tuple


def sid(i):
    return f"pairs-{i:04}"


def exclude(root):
    past = root / "novelty/cases.json"
    if transfer.digest(past) != PRIOR or transfer.digest(root / "xdb/union.sha256") != X:
        raise ValueError("unexpected prior public source lists")
    rows = [i for case in json.loads(past.read_bytes()) for i in case]
    if len(rows) != len(set(rows)) or len(rows) != 1500:
        raise ValueError("unexpected size of the public exclusion list")
    with closing(layer.open_bank(root / "xdb")) as db:
        excluded = novelty.previous_formulas(root, db)
        later = {
            db.execute("select formula from systems where id=?", (i + 1,)).fetchone()[0]
            for i in rows
        }
    if len(excluded) != 39709 or len(later) != 1500 or excluded & later:
        raise ValueError("unexpected overlap between formula lists")
    return excluded | later


def eligible(db, spans, used):
    rng = np.random.default_rng(SEED)
    for raw in rng.permutation(np.arange(transfer.START, transfer.END)):
        i = int(raw)
        if spans["size"][i] <= 0:
            continue
        source, formula, *record = db.execute(
            "select source,formula,numbers,positions,cell from systems where id=?", (i + 1,)
        ).fetchone()
        if source not in transfer.OLD:
            raise ValueError("unexpected public release")
        if formula in used:
            continue
        z = np.frombuffer(record[0], "<i4")
        elements = frozenset(SYMBOL[v] for v in z)
        if not (
            2 <= len(elements) <= 4 and len(z) <= 80 and elements <= ATOMIC_SCATTERING_PARAMS.keys()
        ):
            continue
        if reduced(z.tolist()) != formula:
            raise ValueError("inconsistent reduced formula")
        group = prototype(record)
        if group is None or partition(group) != 6:
            continue
        used.add(formula)
        yield Row(i, elements, group)


def can_use(row, used, counts, chosen):
    return (
        row.index not in used
        and row not in chosen
        and counts[row.group] + sum(v.group == row.group for v in chosen) < CAP
    )


def select(rows, target, a, b, k, used, counts):
    """Draw the same main phase, paired switch phases and optional fourth component."""
    chosen = [target]

    def first(test):
        return next(
            (r for r in rows if test(r.elements) and can_use(r, used, counts, chosen)), None
        )

    main = first(lambda e: a in e and b not in e)
    if main is None:
        return None
    chosen.append(main)
    shared = first(lambda e: b in e and e.isdisjoint(main.elements))
    if shared is None:
        return None
    chosen.append(shared)
    unique = first(
        lambda e: (
            len(e) == len(shared.elements)
            and target.elements.isdisjoint(e)
            and len(e & main.elements) == 1
        )
    )
    if unique is None:
        return None
    chosen.append(unique)
    if k == 4:
        taken = frozenset().union(*(r.elements for r in chosen))
        extra = first(lambda e: e.isdisjoint(taken))
        if extra is None:
            return None
        chosen.append(extra)
    return chosen


def layout(pool, size=N):
    rng = np.random.default_rng([SEED, 1])
    used, counts, draws = set(), Counter(), []
    for target in pool:
        if len(target.elements) != 2 or not can_use(target, used, counts, []):
            continue
        a, b = sorted(target.elements, key=SYMBOL.index)
        if rng.integers(2):
            a, b = b, a
        k = 3 + len(draws) % 2
        chosen = select(pool, target, a, b, k, used, counts)
        if chosen is None:
            chosen = select(pool, target, b, a, k, used, counts)
        if chosen is None:
            continue
        used.update(r.index for r in chosen)
        counts.update(r.group for r in chosen)
        draws.append(chosen)
        if len(draws) == size:
            return draws
    return []


def contexts(chosen):
    if len(chosen) not in (4, 5) or len(set(chosen)) != len(chosen):
        raise ValueError("invalid target and background rows")
    target, main, shared, unique, *extra = chosen
    all_shared = [main, shared, *extra]
    one_unique = [main, unique, *extra]
    first = frozenset().union(*(v.elements for v in all_shared))
    second = frozenset().union(*(v.elements for v in one_unique))
    if not (
        len(target.elements) == 2
        and len(main.elements & target.elements) == 1
        and shared.elements.isdisjoint(main.elements)
        and len(unique.elements & main.elements) == 1
        and unique.elements.isdisjoint(target.elements)
        and len(shared.elements) == len(unique.elements)
        and (not extra or all(extra[0].elements.isdisjoint(x.elements) for x in chosen[:4]))
        and first >= target.elements
        and len(target.elements - second) == 1
        and len(first) == len(second | target.elements)
    ):
        raise ValueError("mispaired background")
    return {"shared": all_shared, "unique": one_unique}


def draw(excluded):
    if transfer.digest(Path("union.sha256")) != novelty.J_HASH:
        raise ValueError("expected the frozen public J bank")
    spans = np.memmap("spans.bin", mode="r", dtype=INDEX)
    if len(spans) != 4639427:
        raise ValueError("unexpected J size")
    with closing(connect()) as db:
        pool = []
        for candidate in eligible(db, spans, set(excluded)):
            pool.append(candidate)
            if len(pool) not in (4096, 8192, 16384):
                continue
            chosen = layout(pool)
            if chosen:
                break
            if len(pool) == 16384:
                raise ValueError("insufficient eligible pairs")
        else:
            raise ValueError("not enough eligible public structures")
        for i, group in enumerate(chosen):
            if len(group) != 4 + i % 2:
                raise ValueError("unexpected number of components")
            contexts(group)
        all_rows = [r for group in chosen for r in group]
        groups = Counter(r.group for r in all_rows)
        formulas = {
            db.execute("select formula from systems where id=?", (r.index + 1,)).fetchone()[0]
            for r in all_rows
        }
        if (
            max(groups.values()) > CAP
            or formulas & excluded
            or len(formulas) != len(all_rows)
            or len(formulas) != 360
        ):
            raise ValueError("unbalanced or repeated structures")
        print(
            "pool, previous formulas, new formulas, types, largest",
            len(pool),
            len(excluded),
            len(formulas),
            len(groups),
            max(groups.values()),
            flush=True,
        )
    return chosen


def exposures(rng, curves, height, baseline, counts):
    """Keep fluence, main intensities and background fixed within a block."""
    signals = []
    target = curves[0]
    for context, power in CONDITIONS:
        switch = 2 if context == "shared" else 3
        parents = np.stack([curves[1], curves[switch], *curves[4:]])
        mean = baseline + height @ parents + power * 0.01 * target
        photons = rng.poisson(counts * mean)
        if not photons.max() > 0:
            raise ValueError("zero signal")
        signals.append(photons / photons.max())
    return np.array(signals, dtype="<f4")


def simulate(task):
    i, block = task
    rng = np.random.default_rng([SEED, 2, i])
    width = float(np.clip(rng.lognormal(np.log(0.08), 0.24), 0.041, 0.156))
    eta = float(rng.uniform(0.21, 0.31))
    alpha = float(rng.uniform(0.585, 0.725))
    voigt = bool(rng.random() < 0.33)
    zero = float(rng.normal(0, 0.0015)) if voigt else 0.0
    curves = [independent.component(r.index, width, eta, alpha, voigt, zero) for r in block]
    height = np.r_[1.0, rng.uniform(0.30, 0.95, len(block) - 3)]
    ang = independent.ANGLE
    level = rng.uniform(0.005, 0.12)
    bg = CubicSpline(np.linspace(5, 90, 11), rng.uniform(0.75, 1.25, 11))(ang)
    bg = level * (np.maximum(bg, 0.35) + rng.uniform(0, 2) * np.exp(-(ang - 5) / 15))
    counts = int(np.exp(rng.uniform(np.log(120), np.log(16000))))
    return exposures(rng, curves, height, bg, counts)


def generate(folder, root, workers):
    if workers < 1 or folder.exists():
        raise ValueError("expected workers and a fresh experiment path")
    blocks = draw(exclude(root))
    with Pool(workers, initializer=independent.initialize) as pool:
        spectra = np.stack(list(pool.imap(simulate, enumerate(blocks))))
    if spectra.shape != (N, len(CONDITIONS), 8501) or not np.isfinite(spectra).all():
        raise ValueError("invalid simulated panel")
    rng = np.random.default_rng([SEED, 3])
    samples, cases, markers, profiles = [], [], [], []
    for i, key in enumerate(rng.permutation(SIZE)):
        j, t = divmod(int(key), len(CONDITIONS))
        context, power = CONDITIONS[t]
        block = blocks[j]
        rows = contexts(block)[context]
        if power:
            rows = [block[0], *rows]
        elements = sorted(set().union(*(r.elements for r in rows)), key=SYMBOL.index)
        samples.append(dict(sample_id=sid(i), elements=elements, wavelength_angstrom=WAVELENGTH))
        cases.append([r.index for r in rows])
        markers.append([j, context, power, block[0].index])
        profiles.append(spectra[j, t])
    inputs = folder / "inputs"
    folder.mkdir()
    inputs.mkdir()
    (inputs / "samples.json").write_text(json.dumps(samples))
    np.savez(
        inputs / "profiles.npz",
        profiles=np.stack(profiles),
        sample_ids=[v["sample_id"] for v in samples],
        two_theta_deg=independent.ANGLE,
    )
    (folder / "cases.json").write_text(json.dumps(cases))
    (folder / "markers.json").write_text(json.dumps(markers))
    with (folder / "draw.sha256").open("x") as f:
        for item in ("cases.json", "markers.json", "inputs/samples.json", "inputs/profiles.npz"):
            print(transfer.digest(folder / item), item, sep="  ", file=f)
    print(
        "draw",
        transfer.digest(folder / "draw.sha256"),
        "profiles",
        hashlib.sha256(np.stack(profiles)).hexdigest(),
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("root", type=Path)
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    generate(args.folder, args.root, args.workers)
