"""Anonymous, ordered two- and three-species derivatives of five ideal lattices.

Generate index-n sublattices in Hermite normal form and enumerate distinct
occupations modulo parent space-group operations, translations and relabeling.
Only ideal geometry is used. No public structures or observations are needed.
"""

import argparse
import hashlib
import json
from collections import Counter
from functools import lru_cache
from itertools import product
from pathlib import Path

import numpy as np
import spglib

from pxrd.prototypes import encyclopedia

SOURCE = "ordered_supercells"
TOL = 1e-6
# Atom limits refer to the primitive decorated cell, before standardization.
LIMITS = {"fcc": 6, "bcc": 6, "sc": 6, "hcp": 8, "diamond": 8}


def lattice(name):
    origin = np.zeros((1, 3))
    fcc = 0.5 * (np.ones((3, 3)) - np.eye(3))
    if name == "fcc":
        return fcc, origin
    if name == "bcc":
        return 0.5 * np.ones((3, 3)) - np.eye(3), origin
    if name == "sc":
        return np.eye(3), origin
    if name == "hcp":
        h = np.array([[1, 0, 0], [-0.5, np.sqrt(0.75), 0], [0, 0, np.sqrt(8 / 3)]])
        return h, np.array([[0, 0, 0], [2 / 3, 1 / 3, 1 / 2]])
    if name == "diamond":
        return fcc, np.array([[0, 0, 0], [0.25, 0.25, 0.25]])
    raise ValueError("unknown parent lattice")


def hermite(index):
    """Lower-triangular row convention. Entries below a pivot are reduced."""
    if index < 1:
        raise ValueError("positive index required")
    for a in range(1, index + 1):
        if index % a:
            continue
        for b in range(1, index // a + 1):
            if index % (a * b):
                continue
            c = index // (a * b)
            for x, y, z in product(range(a), range(a), range(b)):
                yield np.array([[a, 0, 0], [x, b, 0], [y, z, c]])


def operations(cell, points):
    result = spglib.get_symmetry((cell, points, np.ones(len(points), dtype=int)), symprec=TOL)
    if result is None:
        raise ValueError("missing parent space group")
    return result["rotations"], result["translations"]


def distinct(parent, index):
    """Same index and an integer change of basis imply equal sublattices."""
    rotations, _ = operations(*lattice(parent))
    inverse = []
    for h in hermite(index):
        rotated = h @ rotations.transpose((0, 2, 1))
        if inverse:
            candidates = rotated[None] @ np.array(inverse)[:, None]
            if np.any(np.all(np.abs(candidates - np.rint(candidates)) < TOL, axis=(-1, -2))):
                continue
        inverse.append(np.linalg.inv(h))
        yield h


def expand(parent, h):
    matrix, sites = lattice(parent)
    addresses = np.array(list(product(*(range(n) for n in np.diag(h)))))
    points = (addresses[:, None] + sites).reshape(-1, 3) @ np.linalg.inv(h)
    return h @ matrix, points % 1


def permutations(matrix, points):
    """Return actions on the anonymous sites and nonidentity translations."""
    rotations, translations = operations(matrix, points)
    actions = set()
    shifts = set()
    identity = tuple(range(len(points)))
    for a, t in zip(rotations, translations, strict=True):
        delta = (points @ a.T + t)[:, None] - points[None]
        same = np.max(np.abs(delta - np.rint(delta)), axis=-1) < TOL
        if not (np.all(same.sum(axis=0) == 1) and np.all(same.sum(axis=1) == 1)):
            raise ValueError("nonsymmetric site map")
        transform = tuple(map(int, np.argmax(same, axis=1)))
        actions.add(transform)
        if np.array_equal(a, np.eye(3)) and transform != identity:
            shifts.add(transform)
    return sorted(actions), sorted(shifts)


def relabel(values):
    labels = {}
    return tuple(labels.setdefault(t, len(labels)) for t in values)


@lru_cache(maxsize=8)
def partitions(n):
    """Restricted growth words enumerate unlabeled nonempty parts exactly once."""
    if not 1 <= n <= 8:
        raise ValueError("unsupported cell size")

    def grow(x):
        if len(x) == n:
            if max(x) > 0:
                yield x
            return
        for j in range(min(max(x) + 2, 3)):
            yield from grow((*x, j))

    return tuple(grow((0,)))


def arrangements(points, actions, shifts):
    seen = set()
    for values in partitions(len(points)):
        if values in seen:
            continue
        for p in actions:
            seen.add(relabel(values[i] for i in p))
        # Translation must preserve the actual labels, not just their partition.
        if any(all(values[i] == values[j] for i, j in enumerate(t)) for t in shifts):
            continue
        yield values


def conventional(key, matrix, points, values):
    symmetry = spglib.get_symmetry_dataset((matrix, points, np.array(values) + 1), symprec=TOL)
    if symmetry is None:
        raise ValueError("invalid decorated cell")
    if symmetry.number < 3:
        return "triclinic"
    if len(symmetry.std_types) > 48:
        return "oversized"
    if len(np.unique(symmetry.mapping_to_primitive)) != len(values):
        raise ValueError("a nonprimitive assignment escaped the translation test")
    cell = symmetry.std_lattice
    if np.linalg.det(cell) <= 0:
        raise ValueError("invalid handedness")
    cell = cell / np.linalg.det(cell) ** (1 / 3)
    return dict(
        identifier=key,
        family=encyclopedia.family(symmetry.number),
        space_group=int(symmetry.number),
        cell=cell.tolist(),
        frac=(symmetry.std_positions % 1).tolist(),
        sites=list(map(int, relabel(symmetry.std_types))),
    )


def generate(limits=LIMITS):
    models = []
    stats = {}
    for name, maximum in limits.items():
        _, sites = lattice(name)
        counts = Counter()
        for index in range(1, maximum // len(sites) + 1):
            if index * len(sites) < 2:
                continue
            for j, h in enumerate(distinct(name, index)):
                counts["cells"] += 1
                matrix, points = expand(name, h)
                actions, shifts = permutations(matrix, points)
                if len(shifts) != index - 1:
                    raise ValueError("incomplete translation subgroup")
                for word in arrangements(points, actions, shifts):
                    key = f"ordered-{name}-{index}-{j}-" + "".join(map(str, word))
                    result = conventional(key, matrix, points, word)
                    if isinstance(result, str):
                        counts[result] += 1
                    else:
                        counts[result["family"]] += 1
                        counts["binary" if max(word) == 1 else "ternary"] += 1
                        models.append(result)
        stats[name] = dict(counts)
    return dict(
        summary=dict(source=SOURCE, limits=limits, parents=stats, eligible=len(models)),
        models=models,
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    archive = generate()
    body = json.dumps(archive, separators=(",", ":"), allow_nan=False).encode()
    with args.output.open("xb") as f:
        f.write(body)
    print(json.dumps(archive["summary"], indent=2))
    print("sha256", hashlib.sha256(body).hexdigest())
