"""Assign all occupied orbits of an anonymous conventional cell to 2 or 3 species.

Keep exact positions, lattice ratios and entire orbits. No spectra, chemical
identities, challenge metadata, or simulated ground truth enter extraction.
"""

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from functools import cache
from pathlib import Path

import numpy as np
import spglib

from pxrd.prototypes import cells, decorate, variants
from pxrd.prototypes.encyclopedia import family

INPUTS = {
    **cells.OTHER,
    **variants.CENTRES,
    "variants.json": "55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3",
}
DIGEST = "8dd8b8208116f57fd02f98245da8c39115d58921db8d150661adaafeb11c7d99"
MAXIMUM = 24
POOL = 32
CAP = 6000
SYMPREC = 0.01
REFERENCE = 20


def canonical(sequence):
    labels = {}
    return tuple(labels.setdefault(x, len(labels)) for x in sequence)


@cache
def divisions(n):
    """Restricted growth strings. Adding a new label is possible only in order."""
    if n not in (3, 4):
        raise ValueError("expected three or four occupied orbits")

    def visit(a):
        if len(a) == n:
            if max(a) in (1, 2):
                yield a
            return
        for v in range(min(3, max(a) + 2)):
            yield from visit((*a, v))

    return tuple(visit((0,)))


def alternatives(numbers, equivalent, letters):
    """Yield the anonymous Wyckoff key and an atom labels vector for each assignment."""
    x = canonical(numbers)
    if not len(x) == len(equivalent) == len(letters):
        raise ValueError("unexpected orbit metadata")
    groups = canonical(equivalent)
    n = len(set(groups))
    if n not in (3, 4):
        return
    orbits = []
    for i in range(n):
        indices = [j for j, g in enumerate(groups) if g == i]
        if len({(letters[j], x[j]) for j in indices}) != 1:
            raise ValueError("an orbit must contain one species with one Wyckoff letter")
        orbits.append((letters[indices[0]], len(indices)))
    for partition in divisions(n):
        labels = tuple(partition[j] for j in groups)
        if x == labels:
            continue
        occupancy = [[] for _ in range(max(partition) + 1)]
        for symbol, orbit in zip(partition, orbits, strict=True):
            occupancy[symbol].append(orbit)
        key = tuple(sorted(tuple(sorted(g)) for g in occupancy))
        yield key, labels


def sources(root):
    seen = {}
    for file, pin in INPUTS.items():
        data = (root / file).read_bytes()
        if hashlib.sha256(data).hexdigest() != pin:
            raise ValueError("unregistered anonymous library")
        for row in json.loads(data)["models"]:
            name = row["identifier"]
            if row != seen.setdefault(name, row):
                raise ValueError("a repeated identifier has different coordinates")
    return seen


def order(name, labels):
    return hashlib.sha256(name.encode("utf-8") + b"\0" + bytes(labels)).digest()


def collect(rows):
    groups, stats = defaultdict(list), Counter()
    for name, row in rows.items():
        if row["family"] not in ("axial", "ortho") or len(row["sites"]) > MAXIMUM:
            stats["out_of_scope"] += 1
            continue
        motif = decorate.from_json(row)
        n = len(motif.sites)
        lattice = motif.cell * np.cbrt(REFERENCE * n)
        info = spglib.get_symmetry_dataset((lattice, motif.frac, motif.sites + 1), symprec=SYMPREC)
        if info is None or not 16 <= info.number <= 194 or family(info.number) != motif.family:
            stats["other_symmetry"] += 1
            continue
        orbits = len(set(info.equivalent_atoms))
        if orbits not in (3, 4):
            stats["other_orbits"] += 1
            continue
        stats["orbits_" + str(orbits)] += 1
        for occ, labels in alternatives(motif.sites, info.equivalent_atoms, info.wyckoffs):
            key = motif.family, int(info.number), n, occ
            groups[key].append((order(name, labels), name, labels))
            stats["assignments"] += 1
    return groups, stats


def representatives(rows, groups):
    """Tie-break by immutable content, never the order of the source files."""
    choices = defaultdict(list)
    for (kind, _, _, occ), assignments in sorted(groups.items()):
        items = []
        for priority, name, labels in sorted(assignments)[:POOL]:
            row = rows[name]
            model = dict(family=kind, frac=row["frac"], cell=row["cell"], sites=list(labels))
            vector = np.log(np.linalg.norm(model["cell"], axis=1))
            items.append((priority, vector, model))
        for j, (priority, _, selected) in enumerate(variants.diverse(items)):
            choices[kind + str(len(occ))].append((j, priority, selected))
    return choices


def extract(root, output):
    if output.exists():
        raise FileExistsError(output)
    rows = sources(root)
    groups, stats = collect(rows)
    print(len(rows), len(groups), dict(stats), flush=True)
    choices = representatives(rows, groups)
    if set(choices) != {"axial2", "axial3", "ortho2", "ortho3"}:
        raise ValueError("incomplete assignment families")
    models = []
    for key, bucket in sorted(choices.items()):
        print(key, len(bucket), flush=True)
        for _, _, selected in sorted(bucket, key=lambda x: x[:2])[:CAP]:
            models.append(dict(selected, identifier=f"parts-{len(models):06d}"))
    summary = dict(
        inputs=INPUTS,
        raw=len(rows),
        groups=len(groups),
        stats=stats,
        candidates={k: len(v) for k, v in choices.items()},
        counts={k: min(CAP, len(v)) for k, v in choices.items()},
        pool=POOL,
        cap=CAP,
        maximum=MAXIMUM,
        symprec=SYMPREC,
        reference=REFERENCE,
        eligible=len(models),
    )
    data = json.dumps(
        dict(models=models, summary=summary), allow_nan=False, separators=(",", ":")
    ).encode()
    with output.open("xb") as f:
        f.write(data)
    print(len(data), hashlib.sha256(data).hexdigest(), flush=True)


def read(path, pin):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != pin:
        raise ValueError("unregistered partition library")
    doc = json.loads(data)
    models, meta = doc["models"], doc["summary"]
    if (
        meta["inputs"] != INPUTS
        or meta["cap"] != CAP
        or meta["pool"] != POOL
        or meta["symprec"] != SYMPREC
        or meta["reference"] != REFERENCE
        or meta["maximum"] != MAXIMUM
        or len(models) != meta["eligible"]
        or set(meta["counts"]) != {"axial2", "axial3", "ortho2", "ortho3"}
        or not all(1 <= v <= CAP for v in meta["counts"].values())
        or Counter(m["family"] + str(len(set(m["sites"]))) for m in models) != meta["counts"]
        or any(
            set(m) != {"identifier", "cell", "frac", "sites", "family"}
            or m["identifier"] != f"parts-{i:06d}"
            or len(m["sites"]) > MAXIMUM
            or canonical(m["sites"]) != tuple(m["sites"])
            for i, m in enumerate(models)
        )
    ):
        raise ValueError("invalid partition library")
    return models


def libraries(path, pin):
    return variants.blocks(read(path, pin))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("root", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    extract(args.root, args.output)
