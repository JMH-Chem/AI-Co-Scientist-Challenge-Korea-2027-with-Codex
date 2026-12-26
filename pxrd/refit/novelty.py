"""Strict synthetic check for one structure missing from the smaller catalogue.

Generate and evaluate in X. Draw each reduced formula once, excluding all
formulas in 15 earlier synthetic manifests. No labelled competition data.
The inference step only needs two files under inputs/ and a frozen bank.
"""

import argparse
import hashlib
import json
from collections import Counter
from contextlib import closing
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.expand import audit, layer, xbank
from pxrd.expand.merge import reduced
from pxrd.expand.sparse import INDEX
from pxrd.library import ATOMIC_SCATTERING_PARAMS, SYMBOL, connect, get_structure
from pxrd.refit import partial, transfer
from pxrd.search.manifest import partition, prototype

J_HASH = "4f350586963510db6e193d163f7a2b0385efcc895fa3033d972e5fc2991f6efb"
PREVIOUS = "e434c1cadc93e3cb44f7522bed6264faf6c6eb1808725f2aeefd7466b5258f30"
MANIFESTS = [
    f"{folder}/{part}.json"
    for folder in (
        "precision/split",
        "precision/faint",
        "precision/separate",
        "precision/simplex",
        "precision/cohort",
        "afdb/cross",
    )
    for part in (
        ("train", "tune", "test")
        if folder in ("precision/split", "precision/faint")
        else ("tune", "test")
    )
] + ["prospective/cases.json"]
PREFIX = 5236615  # through L inclusive (1-based database IDs)
GROUPS = ("common", "related", "unseen")
ARMS = {
    "j": ("P", "FB", "WINDOW", "PROTECTED", "RECONSIDER"),
    "x": ("P", "FB", "WINDOW"),
}
SEED = 20710227
PER_COUNT = 50
CAP = 24
CATALOGUE_LIMIT = 32


def sid(i):
    return f"novelty-{i:04d}"


def layout(rows, rng, per_count=PER_COUNT):
    n = 4 * per_count
    sizes = {k: len(v) for k, v in rows.items()}
    if sizes != {"common": 22 * per_count, "related": n, "unseen": n}:
        raise ValueError("unbalanced source counts")
    stream = {key: iter(rng.permutation(list(rows[key])).tolist()) for key in GROUPS}
    entries = []
    for name in GROUPS:
        for k in range(1, 5):
            for _ in range(per_count):
                case = [next(stream[name])] + [next(stream["common"]) for _ in range(k - 1)]
                rng.shuffle(case)
                entries.append((case, name))
    rng.shuffle(entries)
    cases, groups = zip(*entries, strict=True)
    return list(cases), list(groups)


def validate(cases, labels, size, per_count=PER_COUNT):
    strata, used = Counter(), set()
    for case, label in zip(cases, labels, strict=True):
        if not 1 <= len(case) <= 4 or label not in GROUPS:
            raise ValueError("invalid synthetic case")
        strata[label, len(case)] += 1
        if sum(row >= PREFIX for row in case) != int(label != "common"):
            raise ValueError("wrong number of new source rows")
        for row in case:
            if (
                type(row) is not int
                or row in used
                or not (transfer.START <= row < transfer.END or PREFIX <= row < size)
            ):
                raise ValueError("invalid or repeated structure")
            used.add(row)
    if strata != {(g, k): per_count for g in GROUPS for k in range(1, 5)}:
        raise ValueError("incomplete mixture strata")


def structure(db, key):
    return Structure.from_str(str(CifWriter(get_structure(db, key))), fmt="cif")


def peers(db, formula, last):
    return [
        row[0]
        for row in db.execute(
            "select id from systems where formula=? and id<=? order by id limit ?",
            (formula, last, CATALOGUE_LIMIT + 1),
        )
    ]


def classify(j, x, formula, key, matcher):
    """Only claim absence after exhausting both lists. Errors exclude a case."""
    jrows = peers(j, formula, 4639427)
    lrows = peers(x, formula, PREFIX)
    if not jrows and not lrows:
        return "unseen"
    if not jrows or not lrows or max(len(jrows), len(lrows)) > CATALOGUE_LIMIT:
        return None
    try:
        target = structure(x, key)
        for bank, options in ((j, jrows), (x, lrows)):
            if any(matcher.fit(target, structure(bank, row)) for row in options):
                return None
    except (ValueError, ArithmeticError, RuntimeError):
        return None
    return "related"


def previous_formulas(root, x):
    """Only read pinned public row lists. X shares their K and earlier prefixes."""
    ids = set()
    manifest = hashlib.sha256()
    for name in MANIFESTS:
        content = (root / name).read_bytes()
        manifest.update((hashlib.sha256(content).hexdigest() + "  " + name + "\n").encode())
        rows = json.loads(content)
        if name == "prospective/cases.json":
            transfer.validate(rows)
        ids.update(i for case in rows for i in case)
    if manifest.hexdigest() != PREVIOUS or not all(
        type(i) is int and 0 <= i < transfer.TOTAL for i in ids
    ):
        raise ValueError("unregistered synthetic manifests")
    formulas = {
        x.execute("select formula from systems where id=?", (row + 1,)).fetchone()[0]
        for row in sorted(ids)
    }
    print("excluded public rows, formulas", len(ids), len(formulas), flush=True)
    return formulas


def available(x, j, spans, used, rng, *, missing, monoclinic=False):
    """Traverse one public pool. The caller adds accepted formulas to used."""
    matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)
    if missing:
        low, high, origins = PREFIX, len(spans), xbank.CORE + xbank.OPTIONAL
    else:
        low, high, origins = transfer.START, transfer.END, transfer.OLD
    for row in rng.permutation(np.arange(low, high)).tolist():
        if not spans["size"][row]:
            continue
        source, formula, *values = x.execute(
            "select source,formula,numbers,positions,cell from systems where id=?", (row + 1,)
        ).fetchone()
        if source not in origins:
            raise ValueError("unexpected public bank ordering")
        if formula in used:
            continue
        numbers = np.frombuffer(values[0], "<i4")
        if reduced(numbers.tolist()) != formula:
            raise ValueError("incorrect reduced formula")
        elements = frozenset(SYMBOL[i] for i in numbers)
        if (
            len(numbers) > 80
            or len(elements) > 4
            or not elements.issubset(ATOMIC_SCATTERING_PARAMS)
        ):
            continue
        group = prototype(values)
        if group is None or partition(group) != 6:
            continue
        if row < PREFIX:
            name = "common"
            other = j.execute(
                "select numbers,positions,cell from systems where id=?", (row + 1,)
            ).fetchone()
            if tuple(values) != other:
                raise ValueError("common source mismatch")
        else:
            if monoclinic and not 3 <= group[0] <= 15:
                continue
            name = classify(j, x, formula, row + 1, matcher)
        if name:
            yield row, source, formula, elements, group, name


def draw(x, j, spans, excluded, rng, *, needed=None):
    used = set(excluded)
    groups = {k: Counter() for k in GROUPS}
    chosen = {k: {} for k in GROUPS}
    if needed is None:
        needed = {"common": 22 * PER_COUNT, "related": 4 * PER_COUNT, "unseen": 4 * PER_COUNT}
    if set(needed) != set(GROUPS) or not all(type(n) is int and n > 0 for n in needed.values()):
        raise ValueError("invalid catalogue group sizes")
    sources = {k: Counter() for k in GROUPS}
    for missing in (False, True):
        for row, source, formula, elements, group, name in available(
            x, j, spans, used, rng, missing=missing
        ):
            if groups[name][group] >= CAP or len(chosen[name]) == needed[name]:
                continue
            used.add(formula)
            groups[name][group] += 1
            sources[name][source] += 1
            chosen[name][row] = elements
            if len(chosen["common"]) == needed["common"] and (
                row < PREFIX or all(len(chosen[k]) == needed[k] for k in GROUPS)
            ):
                break
        else:
            raise ValueError("insufficient distinct held-out formulas")
    for k in GROUPS:
        print(
            k, len(chosen[k]), len(groups[k]), max(groups[k].values()), dict(sources[k]), flush=True
        )
    return chosen


def generate(folder, jpath, prior, workers):
    if transfer.digest(jpath / "union.sha256") != J_HASH:
        raise ValueError("unexpected J bank")
    spans = np.memmap("spans.bin", mode="r", dtype=INDEX)
    rng = np.random.default_rng(SEED)
    with closing(connect()) as x, closing(layer.open_bank(jpath)) as j:
        if (
            j.execute("select count(*) from systems").fetchone()[0] != 4639427
            or x.execute("select count(*) from systems").fetchone()[0] != len(spans)
            or len(spans) <= PREFIX
        ):
            raise ValueError("expected complete X and J banks")
        excluded = previous_formulas(prior, x)
        catalogue = draw(x, j, spans, excluded, rng)
    cases, labels = layout(catalogue, rng)
    validate(cases, labels, len(spans))
    common, related, unseen = (catalogue[name] for name in GROUPS)
    transfer.write_draw(folder, workers, cases, common | related | unseen, SEED, sid, labels=labels)


def registered(folder):
    return {tag: transfer.bank_exports(folder / tag, tag, arms) for tag, arms in ARMS.items()}


def groups_for(case, marker):
    label, heights = marker
    if (
        len(heights) != len(case)
        or label not in GROUPS
        or any(not 0 < v <= 1 for v in heights)
        or max(heights) != 1
    ):
        raise ValueError("incorrect mixture metadata")
    groups = ["all", label, f"{label}-{len(case)}"]
    if min(heights) < 0.1:
        groups.append(label + "-weak")
    missing = next((i for i, row in enumerate(case) if row >= PREFIX), None)
    if missing is not None:
        groups.append("missing")
        if heights[missing] < 0.1:
            groups.append(label + "-missing-weak")
    return groups, missing


def evaluate(job, *, baseline="j-WINDOW"):
    case, marker, exports = job
    groups, missing = groups_for(case, marker)
    refs = [audit.parse(row + 1) for row in case]
    counts = Counter(n=1, phases=len(case))
    result = {}
    for name, (root, files) in exports.items():
        estimated = [transfer.submitted(root, path) for path in files]
        matrix = [[partial.match(r, p) for p in estimated] for r in refs]
        n, certain, possible = partial.matching(matrix)
        if certain != possible:
            raise ValueError("ambiguous correspondence despite formula exclusions")
        result[name] = int(n == len(case) == len(files))
        counts[name] = result[name]
        counts[name + "-matches"] = n
        if missing is not None:
            counts[name + "-missing"] = int(missing in certain)
            if name in ("j-P", "j-FB") and missing in certain:
                raise ValueError("public J retrieval matched an excluded phase")
    for name, ok in result.items():
        counts[name + "-gain"] = int(ok and not result[baseline])
        counts[name + "-loss"] = int(not ok and result[baseline])
    return groups, counts


def score(folder, workers, draw_sha, freeze_sha):
    transfer.verify_draw(folder, draw_sha)
    freeze = folder / "frozen.json"
    if transfer.digest(freeze) != freeze_sha or json.loads(freeze.read_bytes()) != registered(
        folder
    ):
        raise ValueError("unregistered predictions")
    cases = json.loads((folder / "cases.json").read_bytes())
    markers = json.loads((folder / "groups.json").read_bytes())
    validate(
        cases, [name for name, _ in markers], len(np.memmap("spans.bin", mode="r", dtype=INDEX))
    )
    ids = [sid(i) for i in range(transfer.SIZE)]
    jobs = transfer.comparison_jobs(folder, cases, markers, ids, ARMS)
    stats = {}
    with Pool(workers, initializer=audit.setup) as pool:
        for memberships, counts in pool.imap(evaluate, jobs, chunksize=2):
            for group in memberships:
                stats.setdefault(group, Counter()).update(counts)
    return stats


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--workers", type=int, default=1)
    modes = p.add_mutually_exclusive_group(required=True)
    modes.add_argument("--generate", type=Path, nargs=2, metavar=("J", "MANIFEST_ROOT"))
    modes.add_argument("--freeze", action="store_true")
    modes.add_argument("--score", nargs=2, metavar=("DRAW_SHA", "PREDICTIONS_SHA"))
    args = p.parse_args()
    if args.generate:
        generate(args.folder, *args.generate, args.workers)
    elif args.freeze:
        with (args.folder / "frozen.json").open("x") as out:
            json.dump(registered(args.folder), out, indent=2)
        print(transfer.digest(args.folder / "frozen.json"))
    else:
        print(json.dumps(score(args.folder, args.workers, *args.score), indent=2))
