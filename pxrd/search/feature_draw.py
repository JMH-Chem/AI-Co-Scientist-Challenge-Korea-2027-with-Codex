"""A fresh synthetic check of beam policies on the original public bank.

Earlier public row sets are used only to form a formula exclusion set.
Training rows use one-based IDs, all other row lists use zero-based IDs.
"""

import argparse
import json
from collections import Counter
from contextlib import closing
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.common import WAVELENGTH
from pxrd.expand import layer
from pxrd.expand.merge import reduced
from pxrd.expand.sparse import INDEX
from pxrd.library import ATOMIC_SCATTERING_PARAMS, SYMBOL, connect
from pxrd.refit import independent, novelty, weak_pairs
from pxrd.refit.lineup import digest
from pxrd.search.manifest import partition, prototype

SEED = 20731207
SIZE = 1200
ROWS = 4200
CAP = 24
BASE = 3_983_209
UNION = "992489861ce44debd22ebd44f988f2e8fcc90a7a6d74db621d73c9844a4c8e2a"
TRAIN = "8f23ca37dd2d336e2bdc61d461b709067cb1371ee51f6298f9794a189df853ec"
PREVIOUS = "c5ff3b7ab16d90131b32527f27ad2554f4ed6eed1d1492bdd19a73a9612733a9"
INPUTS = ("inputs/samples.json", "inputs/profiles.npz")
PRIVATE = ("cases.json", "conditions.json")


def verify_bank():
    path = Path("union.sha256")
    if digest(path) != UNION or digest(Path("rank_train.json")) != TRAIN:
        raise ValueError("unexpected original bank or training list")
    for row in path.read_text().splitlines():
        value, name = row.split("  ")
        if digest(Path(name)) != value:
            raise ValueError(f"changed catalogue component: {name}")


def verify_draw(path, sha, *, labels=False):
    manifest = path / "draw.sha256"
    if digest(manifest) != sha:
        raise ValueError("invalid draw digest")
    entries = [line.split("  ") for line in manifest.read_text().splitlines()]
    if [name for _, name in entries] != [*INPUTS, *PRIVATE]:
        raise ValueError("unregistered files in synthetic draw")
    for value, name in entries:
        if (labels or name in INPUTS) and digest(path / name) != value:
            raise ValueError("changed synthetic input")


def earlier():
    root = Path(".")
    prior = weak_pairs.exclude(root)
    source = root / "weakpairs/cases.json"
    if digest(source) != PREVIOUS or digest(root / "jdb/union.sha256") != novelty.J_HASH:
        raise ValueError("unexpected previous public rows")
    rows = {i for case in json.loads(source.read_bytes()) for i in case}
    with closing(layer.open_bank(root / "jdb")) as db:
        past = {record(db, i)[0] for i in rows}
    if len(rows) != 360 or len(past) != 360 or prior & past:
        raise ValueError("unexpected overlap with paired panel")
    return past | prior


def record(db, row):
    return db.execute(
        "select formula,numbers,positions,cell from systems where id=?", (row + 1,)
    ).fetchone()


def exclude_training(db, used):
    cases = json.loads(Path("rank_train.json").read_bytes())
    ids = [key - 1 for case in cases for key in case]
    if len(ids) != ROWS or len(set(ids)) != ROWS or min(ids) < 0 or max(ids) >= BASE:
        raise ValueError("invalid public training set")
    groups = set()
    for i in ids:
        formula, *data = record(db, i)
        group = prototype(data)
        if group is None or partition(group) >= 5:
            raise ValueError("training uses reserved types")
        groups.add(group)
        used.add(formula)
    if len(groups) != 1208:
        raise ValueError("unexpected anonymous training groups")
    return groups


def draw(db, excluded, training):
    spans = np.memmap("spans.bin", mode="r", dtype=INDEX)
    if len(spans) != BASE:
        raise ValueError("unexpected original row count")
    counts, rows, elements = Counter(), [], []
    for key in np.random.default_rng(SEED).permutation(BASE):
        i = int(key)
        if not spans["size"][i]:
            continue
        formula, *data = record(db, i)
        if formula in excluded:
            continue
        numbers = np.frombuffer(data[0], "<i4")
        symbols = frozenset(SYMBOL[z] for z in numbers)
        if (
            len(numbers) > 64
            or not 2 <= len(symbols) <= 4
            or not symbols <= ATOMIC_SCATTERING_PARAMS.keys()
        ):
            continue
        if reduced(numbers.tolist()) != formula:
            raise ValueError("inconsistent stored formula")
        group = prototype(data)
        if group is None or partition(group) != 6 or counts[group] >= CAP:
            continue
        if group in training:
            raise ValueError("overlap with training")
        rows.append(i)
        elements.append(symbols)
        counts[group] += 1
        excluded.add(formula)
        if len(rows) == ROWS:
            print(
                "test structures, types, largest",
                len(rows),
                len(counts),
                max(counts.values()),
                flush=True,
            )
            return layout(rows, elements)
    raise ValueError("not enough unseen compositions")


def layout(rows, elements):
    if len(rows) != len(elements) or len(rows) != len(set(rows)) or len(rows) % 7:
        raise ValueError("unbalanced or repeated public rows")
    result = []
    for i in range(0, len(rows), 7):
        for start, end in ((i, i + 3), (i + 3, i + 7)):
            symbols = set().union(*elements[start:end])
            result.append((rows[start:end], sorted(symbols, key=SYMBOL.index)))
    return result


def generate(out, workers):
    if workers < 1 or out.exists():
        raise ValueError("expected workers and a new directory")
    verify_bank()
    used = earlier()
    with closing(connect()) as db:
        groups = exclude_training(db, used)
        print("excluded formulas, training types", len(used), len(groups), flush=True)
        samples = draw(db, used, groups)
    if len(samples) != SIZE:
        raise ValueError("incomplete sample set")
    jobs = [((SEED, 1, i), rows) for i, (rows, _) in enumerate(samples)]
    observations = []
    with Pool(workers, initializer=independent.initialize) as pool:
        for i, result in enumerate(pool.imap(independent.sample, jobs, chunksize=3), 1):
            observations.append(result)
            if i % 100 == 0:
                print(i, "simulated", flush=True)
    cases, meta, inputs, data = [], [], [], []
    for j, i in enumerate(np.random.default_rng([SEED, 2]).permutation(SIZE)):
        rows, elements = samples[i]
        signal, conditions = observations[i]
        cases.append(rows)
        meta.append(conditions)
        inputs.append(
            dict(sample_id=f"features-{j:04}", elements=elements, wavelength_angstrom=WAVELENGTH)
        )
        data.append(signal)
    scans = np.stack(data)
    if (
        scans.shape != (SIZE, 8501)
        or not np.isfinite(scans).all()
        or not np.all(scans.max(axis=1) == 1)
    ):
        raise ValueError("invalid signal")
    out.mkdir()
    (out / "inputs").mkdir()
    for path, obj in zip([INPUTS[0], *PRIVATE], [inputs, cases, meta], strict=True):
        (out / path).write_text(json.dumps(obj, allow_nan=False))
    np.savez(
        out / INPUTS[1],
        profiles=scans,
        sample_ids=[r["sample_id"] for r in inputs],
        two_theta_deg=independent.ANGLE,
    )
    with (out / "draw.sha256").open("x") as f:
        for name in (*INPUTS, *PRIVATE):
            print(digest(out / name), name, sep="  ", file=f)
    sha = digest(out / "draw.sha256")
    verify_draw(out, sha, labels=True)
    print("draw.sha256", sha, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    args = parser.parse_args()
    generate(args.folder, args.workers)
