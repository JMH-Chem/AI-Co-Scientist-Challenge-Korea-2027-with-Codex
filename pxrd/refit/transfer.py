"""Prospective synthetic check on new public rows, separate from all official data.

Run the generator and the scorer only in K. Use a separate directory for
each bank's input-only replay. Compare CIFs, never row numbers across banks.
"""

import argparse
import hashlib
import json
from collections import Counter
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.common import WAVELENGTH
from pxrd.coverage import distinct_match
from pxrd.expand import audit
from pxrd.expand.sparse import INDEX
from pxrd.library import ATOMIC_SCATTERING_PARAMS, SYMBOL, connect
from pxrd.refit import independent, partial
from pxrd.refit.lineup import RUNS, check
from pxrd.search.manifest import partition, prototype

START, END, TOTAL = 4321869, 4597832, 5199597
OLD = ("alex_ps", "alex_scan", "mp26c")
NEW = ("viva_aflow",)
SEED = 20540325
SIZE = 600
ARMS = ("P", "FB", "FBCA", "SUB", "WINDOW")
TAGS = ("n", "j", "k")


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def candidates(db, spans, low, high, sources, needed, rng):
    """Read new rows only, outside all older synthetic and donor row ranges."""
    result, groups = {}, Counter()
    for idx in rng.permutation(np.arange(low, high)).tolist():
        if not spans["size"][idx]:
            continue
        source, *row = db.execute(
            "select source,numbers,positions,cell from systems where id=?", (idx + 1,)
        ).fetchone()
        if source not in sources:
            raise ValueError("unexpected public source order")
        numbers = np.frombuffer(row[0], "<i4")
        elements = frozenset(SYMBOL[n] for n in numbers)
        if (
            len(numbers) > 80
            or len(elements) > 4
            or not elements.issubset(ATOMIC_SCATTERING_PARAMS)
        ):
            continue
        group = prototype(row)
        if group is None or partition(group) != 6 or groups[group] >= 24:
            continue
        groups[group] += 1
        result[idx] = elements
        if len(result) == needed:
            print(sources, len(result), len(groups), max(groups.values()), flush=True)
            return result
    raise ValueError("insufficient held-out groups")


def layout(old, new, rng, size=SIZE):
    if size % 8 or len(old) != size * 2 or len(new) != size // 2:
        raise ValueError("expected balanced phase counts and source availability")
    original = iter(rng.permutation(list(old)).tolist())
    extra = iter(rng.permutation(list(new)).tolist())
    cases = []
    for missing in (False, True):
        for n in range(1, 5):
            for _ in range(size // 8):
                rows = [next(original) for _ in range(n - missing)]
                if missing:
                    rows.append(next(extra))
                rng.shuffle(rows)
                cases.append(rows)
    rng.shuffle(cases)
    validate(cases, size)
    return cases


def validate(cases, size=SIZE):
    counts, used = Counter(), set()
    for rows in cases:
        if not 1 <= len(rows) <= 4:
            raise ValueError("bad phase count")
        for r in rows:
            if type(r) is not int or not START <= r < TOTAL or r in used:
                raise ValueError("unexpected or reused synthetic phase")
            used.add(r)
        counts[(len(rows), sum(r >= END for r in rows))] += 1
    if len(cases) != size or counts != {(k, m): size // 8 for k in range(1, 5) for m in (0, 1)}:
        raise ValueError("incorrect source or mixture balance")


def sid(i):
    return f"prospective-{i:04d}"


def generate(folder, workers):
    rng = np.random.default_rng(SEED)
    spans = np.memmap("spans.bin", mode="r", dtype=INDEX)
    if len(spans) != TOTAL:
        raise ValueError("run generation in K")
    db = connect()
    try:
        old = candidates(db, spans, START, END, OLD, SIZE * 2, rng)
        new = candidates(db, spans, END, TOTAL, NEW, SIZE // 2, rng)
    finally:
        db.close()
    cases = layout(old, new, rng)
    write_draw(folder, workers, cases, old | new, SEED, sid)


def write_draw(folder, workers, cases, catalogue, seed, identifier, *, labels=None, size=SIZE):
    """Render the ordered cases independently of catalogue availability."""
    if (
        size not in (SIZE, 1200)
        or len(cases) != size
        or (labels is not None and len(labels) != size)
    ):
        raise ValueError("unexpected synthetic case count")
    samples = [
        dict(
            sample_id=identifier(i),
            elements=sorted(set().union(*(catalogue[r] for r in rows))),
            wavelength_angstrom=WAVELENGTH,
        )
        for i, rows in enumerate(cases)
    ]
    jobs = [((seed + 1, i), rows) for i, rows in enumerate(cases)]
    with Pool(workers, initializer=independent.initialize) as pool:
        data = []
        for i, item in enumerate(pool.imap(independent.sample, jobs, chunksize=2), 1):
            data.append(item)
            if i % 100 == 0:
                print("generated", i, flush=True)
    store_draw(folder, cases, samples, data, size=size, labels=labels)


def store_draw(folder, cases, samples, data, *, size, labels, pairs=None):
    if any(len(items) != size for items in (cases, samples, data)):
        raise ValueError("unexpected number of observations")
    profiles = np.stack([v for v, _ in data])
    if profiles.shape != (size, 8501) or not np.isfinite(profiles).all():
        raise ValueError("invalid synthetic profiles")
    folder.mkdir()
    inputs = folder / "inputs"
    inputs.mkdir()
    (inputs / "samples.json").write_text(json.dumps(samples))
    np.savez(
        inputs / "profiles.npz",
        profiles=profiles,
        sample_ids=[s["sample_id"] for s in samples],
        two_theta_deg=independent.ANGLE,
    )
    (folder / "cases.json").write_text(json.dumps(cases))
    (folder / "stress.json").write_text(json.dumps([item["stress"] for _, item in data]))
    files = ["cases.json", "stress.json", "inputs/samples.json", "inputs/profiles.npz"]
    if labels is not None:
        with (folder / "groups.json").open("x") as f:
            json.dump(
                [[name, info["height"]] for name, (_, info) in zip(labels, data, strict=True)], f
            )
        files.append("groups.json")
    if pairs is not None:
        if len(pairs) != size or labels is None:
            raise ValueError("unregistered pairing")
        (folder / "pairs.json").write_text(json.dumps(pairs, allow_nan=False))
        files.append("pairs.json")
    with (folder / "draw.sha256").open("x") as out:
        for filename in files:
            print(digest(folder / filename), filename, sep="  ", file=out)
    print("draw", digest(folder / "draw.sha256"), "profiles", hashlib.sha256(profiles).hexdigest())


def bank_exports(directory, tag, arms=ARMS):
    files = {}
    for arm in arms:
        suffix, ending = RUNS[arm]
        stem = tag + suffix
        name = stem + ending
        files[arm] = check(directory, stem, name)
    return files


def exports(folder):
    """Identify all frozen comparisons. This step cannot see simulation metadata."""
    return {tag: bank_exports(folder / tag, tag) for tag in TAGS}


@lru_cache(maxsize=1024)
def submitted(root, file):
    return partial.load(root, file)


def match_ordered(target, prediction):
    if len(target) != len(prediction):
        return False
    return distinct_match(
        [[i for i, p in enumerate(prediction) if partial.match(t, p)] for t in target]
    )


def evaluate(job):
    rows, stress, paths = job
    refs = [audit.parse(row + 1) for row in rows]
    hits = {}
    for name, (root, files) in paths.items():
        if not 1 <= len(files) <= 4:
            raise ValueError("empty or oversized prediction")
        hits[name] = match_ordered(refs, [submitted(root, p) for p in files])
    groups = ["all", "transfer" if max(rows) >= END else "control"]
    groups.append(groups[1] + "-" + str(len(rows)))
    if stress:
        groups.append(groups[1] + "-weak")
    return groups, hits


def task_list(folder, cases, stress, *, tags=TAGS, arms=ARMS):
    if len(stress) != SIZE or any(type(v) is not bool for v in stress):
        raise ValueError("expected one simulation marker per observation")
    ids = [sid(i) for i in range(SIZE)]
    yield from comparison_jobs(folder, cases, stress, ids, {tag: arms for tag in tags})


def comparison_jobs(folder, cases, markers, ids, comparisons):
    if len(ids) != len(cases) or len(ids) != len(set(ids)) or len(markers) != len(ids):
        raise ValueError("unmatched or repeated identifiers")
    submissions = {}
    for tag, arms in comparisons.items():
        bank = folder / tag
        if (bank / "pxrd-challenge/inputs").resolve(strict=True) != (folder / "inputs").resolve():
            raise ValueError("submission and input paths disagree")
        for arm in arms:
            suffix, ending = RUNS[arm]
            root = (bank / "runs" / (tag + suffix + ending)).resolve(strict=True)
            answers = json.loads((root / "predictions.json").read_bytes())
            if set(ids) != answers.keys():
                raise ValueError("mismatched prediction keys")
            submissions[f"{tag}-{arm}"] = root, answers
    for i, target in enumerate(cases):
        yield target, markers[i], {key: (r, d[ids[i]]) for key, (r, d) in submissions.items()}


def verify_draw(folder, expected_draw):
    if digest(folder / "draw.sha256") != expected_draw:
        raise ValueError("unregistered simulation")
    for line in (folder / "draw.sha256").read_text().splitlines():
        sha, name = line.split("  ")
        if digest(folder / name) != sha:
            raise ValueError("simulation changed")


def score(folder, workers, expected_draw, expected_freeze):
    verify_draw(folder, expected_draw)
    freeze = folder / "frozen.json"
    if digest(freeze) != expected_freeze or json.loads(freeze.read_bytes()) != exports(folder):
        raise ValueError("frozen prediction changed")
    cases = json.loads((folder / "cases.json").read_bytes())
    validate(cases)
    stress = json.loads((folder / "stress.json").read_bytes())
    scores = {}
    with Pool(workers, initializer=audit.setup) as pool:
        for groups, hits in pool.imap(evaluate, task_list(folder, cases, stress), chunksize=2):
            for group in groups:
                counts = scores.setdefault(group, Counter())
                counts["n"] += 1
                for k, ok in hits.items():
                    counts[k] += int(ok)
                for tag in TAGS:
                    for other in ("P", "FB", "SUB"):
                        a, b = hits[tag + "-" + other], hits[tag + "-WINDOW"]
                        counts[f"{tag}-gain-{other}"] += int(b and not a)
                        counts[f"{tag}-loss-{other}"] += int(a and not b)
                for tag in ("j", "k"):
                    a, b = hits["n-WINDOW"], hits[tag + "-WINDOW"]
                    counts[tag + "-gain-n"] += int(b and not a)
                    counts[tag + "-loss-n"] += int(a and not b)
    return scores


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    parser.add_argument("--workers", type=int, default=1)
    command = parser.add_mutually_exclusive_group(required=True)
    command.add_argument("--generate", action="store_true")
    command.add_argument("--freeze", action="store_true")
    command.add_argument("--score", nargs=2, metavar=("DRAW_SHA256", "FREEZE_SHA256"))
    args = parser.parse_args()
    if args.generate:
        generate(args.folder, args.workers)
    elif args.freeze:
        print(json.dumps(exports(args.folder), indent=2))
    else:
        print(json.dumps(score(args.folder, args.workers, *args.score), indent=2))
