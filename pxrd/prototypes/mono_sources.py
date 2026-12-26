"""Conventional unique-b monoclinic cells from the anonymous Alexandria archive."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

from pxrd.prototypes import alexandria, variants

DIGEST = "078c20417f5466c483f03bb987858423379db2bfd8f43b30694c35dce6becf46"
INCLINED = "39a531232a5e0b00664474f0f3ded215cac9452573962d66691b3d216d896a2e"


def metric(cell):
    a, b, c = np.linalg.norm(cell, axis=1)
    gram = np.asarray(cell) @ np.asarray(cell).T
    cos = gram[0, 2] / (a * c)
    if (
        not np.allclose(gram[1], [0, b * b, 0], atol=1e-7)
        or not -0.82 < cos < 1e-6
        or not np.isclose(np.linalg.det(cell), 1)
    ):
        raise ValueError("expected a normalized unique-b cell with obtuse beta")
    return a, b, c, cos


def condition(model):
    """Rebase an extremely obtuse pair without changing any Cartesian site.

    Subtract the nearest multiple of the shorter axis, then choose an
    obtuse angle. The sign of b may change to keep a right-handed cell.
    """
    cell = np.asarray(model["cell"], dtype=float)
    transform = np.eye(3, dtype=int)
    for _ in range(12):
        a, _, c = transform @ cell
        if a @ c > 1.0e-8 * np.linalg.norm(a) * np.linalg.norm(c):
            transform[1:] *= -1
            c = -c
        if a @ c > -0.82 * np.linalg.norm(a) * np.linalg.norm(c):
            break
        i, j = (0, 2) if a @ a >= c @ c else (2, 0)
        multiple = int(np.rint((a @ c) / min(a @ a, c @ c)))
        transform[i] -= multiple * transform[j]
    if np.array_equal(transform, np.eye(3)):
        return model
    inverse = np.rint(np.linalg.inv(transform)).astype(int)
    if not np.array_equal(inverse @ transform, np.eye(3)) or not np.isclose(
        np.linalg.det(transform), 1
    ):
        raise ValueError("invalid change of lattice basis")
    revised = transform @ cell
    metric(revised)
    frac = (np.asarray(model["frac"]) @ inverse) % 1
    return dict(model, cell=revised.tolist(), frac=frac.tolist(), basis=transform.tolist())


def select(types):
    seen = set()
    for key, entries in sorted(types.items()):
        group, _, _ = key
        if not 3 <= group <= 15:
            raise ValueError("unexpected monoclinic group")
        for name, _, model in variants.diverse(entries):
            label = "alex-" + Path(name).stem
            if label in seen or model["family"] != "oblique":
                raise ValueError("unexpected donor")
            seen.add(label)
            model = condition(model)
            metric(model["cell"])
            yield dict(model, identifier=label, spacegroup=group)


def extract(source, output):
    types, total, omitted = alexandria.collect(source, monoclinic=True)
    models = list(select(types))
    if not models:
        raise ValueError("empty monoclinic library")
    summary = dict(
        source=alexandria.SOURCE,
        edition=alexandria.EDITION,
        minimum=variants.MINIMUM,
        limit=variants.LIMIT,
        total=total,
        accepted=total - sum(omitted.values()),
        groups=len(types),
        eligible=len(models),
        rebased=sum("basis" in m for m in models),
        arity=Counter(len(set(m["sites"])) for m in models),
        spacegroup=Counter(m["spacegroup"] for m in models),
    )
    body = json.dumps(dict(summary=summary, models=models), allow_nan=False, separators=(",", ":"))
    with output.open("x") as out:
        out.write(body)
    print(summary, hashlib.sha256(body.encode()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    extract(args.source, args.output)
