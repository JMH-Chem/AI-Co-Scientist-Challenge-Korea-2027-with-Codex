"""Conventional unique-b monoclinic cells from the anonymous Alexandria archive."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

from pxrd.prototypes import alexandria, variants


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
