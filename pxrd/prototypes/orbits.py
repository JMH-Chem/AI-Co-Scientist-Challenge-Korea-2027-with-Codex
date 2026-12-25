"""Enumerate small axial cells from space-group operations alone.

A grid site is retained if the average linear part of its stabilizer has
zero trace in the basal plane. The only admitted free direction is c.
No templates, scans, species, reference structures or frequencies are read.
"""

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from functools import lru_cache
from itertools import chain, combinations, product
from pathlib import Path

import numpy as np
import spglib

from pxrd.prototypes import ordering

DIGEST = "bded1b300c1eeb4e99f77faf949594c5be79a2dd39d1c05992467afed38d725c"
GRID = 24
SIZE = 24
MINIMUM = 0.50
CAP = 6000
POWERS = np.array([GRID**2, GRID, 1])
POINTS = np.indices((GRID,) * 3).reshape(3, -1).T.copy()
RATIOS = np.geomspace(1 / 3, 6, 129)
OFFSETS = np.array(list(product((-1, 0, 1), repeat=2)))


@lru_cache(maxsize=1)
def halls():
    table = {}
    for h in range(1, 531):
        group = spglib.get_spacegroup_type(h)
        if 75 <= group.number <= 194:
            table.setdefault(group.number, h)
    if sorted(table) != list(range(75, 195)):
        raise ValueError("incomplete axial settings")
    return table


@lru_cache(maxsize=120)
def operations(number):
    data = spglib.get_symmetry_from_database(halls()[number])
    rot = data["rotations"].astype(int)
    offset = data["translations"] * GRID
    if (
        rot[:, :2, 2].any()
        or rot[:, 2, :2].any()
        or not np.all(np.abs(rot[:, 2, 2]) == 1)
        or not np.allclose(offset, np.rint(offset), atol=1e-8, rtol=0)
    ):
        raise ValueError("expected integral operations in a conventional axial setting")
    return rot, np.rint(offset).astype(int)


def orbits(number):
    rot, shift = operations(number)
    basal = np.zeros(len(POINTS), dtype=int)
    axial = np.zeros_like(basal)
    # Sums of traces are stabilizer order times the corresponding ranks.
    # Work in integer fractional units so that no site tolerance is needed.
    for r, t in zip(rot, shift, strict=True):
        fixed = np.all((POINTS @ (r - np.eye(3, dtype=int)).T + t) % GRID == 0, axis=1)
        basal[fixed] += r[0, 0] + r[1, 1]
        axial[fixed] += r[2, 2]
    if basal.min() < 0 or axial.min() < 0:
        raise ValueError("invalid stabilizer ranks")
    polar = bool(np.all(rot[:, 2, 2] == 1))
    base, variable = [], []
    for key in np.flatnonzero(basal == 0):
        image = (rot @ POINTS[key] + shift) % GRID
        codes = image @ POWERS
        if codes.min() != key:
            continue
        positions = tuple(map(int, np.unique(codes)))
        if len(positions) > SIZE:
            continue
        if not axial[key] or (polar and np.any(image[:, 2] == 0)):
            base.append(positions)
        else:
            variable.append(positions)
    return base, variable


def selections(base, variable):
    for k in range(2, 5):
        for extra in chain([()], ((site,) for site in variable)):
            for fixed in combinations(base, k - len(extra)):
                cell = fixed + extra
                if sum(map(len, cell)) <= SIZE:
                    yield tuple(sorted(cell))


@lru_cache(maxsize=2)
def point_group(hexagonal):
    return np.unique(operations(191 if hexagonal else 123)[0], axis=0)


def normalize(points, hexagonal):
    """Choose the smallest geometry first. Keep all its color permutations."""
    images = points @ point_group(hexagonal).transpose(0, 2, 1)
    relative = (images[:, None] - images[:, :, None]) % GRID
    encoded = (relative @ POWERS).reshape(-1, len(points))
    order = encoded.argsort(axis=1)
    choices = np.take_along_axis(encoded, order, axis=1)
    best = choices[np.lexsort(choices[:, ::-1].T)[0]]
    return tuple(map(int, best)), order[np.all(choices == best, axis=1)]


def labels(cell, permutations):
    original = np.repeat(np.arange(len(cell)), list(map(len, cell)))
    mappings = set(map(tuple, original[permutations]))
    for word in ordering.partitions(len(cell)):
        yield min(ordering.relabel(word[i] for i in mapping) for mapping in mappings)


def pack(coords, hexagonal):
    """Maximize shortest periodic separation in mean interatomic units."""
    n = len(coords)
    x = POINTS[list(coords)] / GRID
    delta = x[np.triu_indices(n, 1)[0]] - x[np.triu_indices(n, 1)[1]]
    dz = delta[:, 2] - np.rint(delta[:, 2])
    if hexagonal:
        uv = delta[:, None, :2] + OFFSETS
        horiz = (uv[..., 0] ** 2 + uv[..., 1] ** 2 - uv[..., 0] * uv[..., 1]).min(axis=1)
    else:
        uv = delta[:, :2] - np.rint(delta[:, :2])
        horiz = np.sum(uv**2, axis=1)
    area = np.sqrt(0.75) if hexagonal else 1.0
    # Include each atom's own nearest nonzero lattice translation.
    nearest = np.minimum(1.0, RATIOS**2)
    nearest = np.minimum(nearest, np.min(horiz[:, None] + np.outer(dz**2, RATIOS**2), axis=0))
    scaled = np.sqrt(nearest) / np.cbrt(area * RATIOS / n)
    i = np.argmax(scaled)
    if scaled[i] < MINIMUM:
        return None
    cell = np.diag([1.0, 1.0, RATIOS[i]])
    if hexagonal:
        cell[1] = [-0.5, area, 0.0]
    return (cell / np.cbrt(area * RATIOS[i])).tolist()


def rank(record):
    hexagonal, coords, sites = record
    key = bytes([hexagonal, len(coords)]) + np.asarray(coords, ">u2").tobytes() + bytes(sites)
    return hashlib.sha256(key).digest(), record


def build(numbers):
    counts = Counter()
    seen = set()
    cells = {}
    groups = defaultdict(set)
    for number in numbers:
        hexagonal = number >= 143
        base, variable = orbits(number)
        counts["groups"] += 1
        counts["base"] += len(base)
        counts["variable"] += len(variable)
        for cell in selections(base, variable):
            counts["enumerated"] += 1
            if (hexagonal, cell) in seen:
                continue
            seen.add((hexagonal, cell))
            points = POINTS[list(chain.from_iterable(cell))]
            coords, orient = normalize(points, hexagonal)
            if (hexagonal, coords) not in cells:
                cells[hexagonal, coords] = pack(coords, hexagonal)
            if cells[hexagonal, coords] is None:
                continue
            for sites in labels(cell, orient):
                counts["assigned"] += 1
                groups[hexagonal, max(sites) + 1].add((hexagonal, coords, sites))
        if number % 10 == 0 or number == 194:
            print(number, len(seen), sum(map(len, groups.values())), flush=True)

    counts["site_sets"] = len(seen)
    counts["geometries"] = len(cells)
    counts["packing_failed"] = sum(cell is None for cell in cells.values())
    counts["unique"] = sum(map(len, groups.values()))
    models = []
    sizes = {}
    for (hexagonal, arity), group in sorted(groups.items()):
        sizes[("hex" if hexagonal else "square") + str(arity)] = len(group)
        for _, coords, sites in sorted(group, key=rank)[:CAP]:
            models.append(
                dict(
                    identifier=f"orbits-{len(models):06}",
                    family="axial",
                    cell=cells[hexagonal, coords],
                    frac=(POINTS[list(coords)] / GRID).tolist(),
                    sites=sites,
                )
            )
    return dict(
        summary=dict(
            source="axial-orbits",
            spglib=spglib.__version__,
            grid=GRID,
            minimum=MINIMUM,
            capacity=CAP,
            statistics=counts,
            groups=sizes,
            selected=len(models),
        ),
        models=models,
    )


def read(path):
    data = path.read_bytes()
    if hashlib.sha256(data).hexdigest() != DIGEST:
        raise ValueError("changed symmetry-only axial catalogue")
    doc = json.loads(data)
    meta, models = doc["summary"], doc["models"]
    if (
        meta["source"] != "axial-orbits"
        or meta["spglib"] != "2.8.0"
        or meta["statistics"]["groups"] != 120
        or meta["minimum"] != MINIMUM
        or meta["grid"] != GRID
        or meta["capacity"] != CAP
        or len(models) != meta["selected"]
        or len(models) != sum(min(n, CAP) for n in meta["groups"].values())
        or any(
            set(m) != {"identifier", "cell", "family", "sites", "frac"}
            or m["identifier"] != f"orbits-{i:06}"
            or m["family"] != "axial"
            or len(set(m["sites"])) not in (2, 3)
            or not 2 <= len(m["sites"]) <= SIZE
            for i, m in enumerate(models)
        )
    ):
        raise ValueError("unexpected orbit constraints")
    return models


def libraries(path):
    from pxrd.prototypes import variants

    return (variants.blocks(read(path))[0],)


def export(output):
    if output.exists():
        raise ValueError("expected a new catalogue path")
    doc = build(range(75, 195))
    data = json.dumps(doc, separators=(",", ":"), sort_keys=True, allow_nan=False).encode()
    with output.open("xb") as fp:
        fp.write(data)
    print(doc["summary"])
    print(hashlib.sha256(data).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    export(p.parse_args().output)
