"""Anonymous alternative geometries from the pinned Alexandria CIF archive.

Only public geometries are inspected. Keep the original representative as
the centre of a group, then search for two other, separated geometries.
For groups absent from the two earlier libraries, also emit the centre.
"""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from pymatgen.core import Lattice

from pxrd.prototypes import alexandria

CENTRES = {
    "axis-templates.json": "0c6f75ca0b6adbb6e6541dc98bf4361ceb78e5dbd7793ce954d1b2b7c87bc130",
    "alex.json": "2cebcac0f298e13b8a5a12183eebb50dea6d8f4a8487c30ad0ba5fe1b143c081",
}
MINIMUM = 0.01
LIMIT = 3


def descriptor(vector, model):
    """Log lengths and all pair distances in a volume-one conventional cell."""
    coords = np.asarray(model["frac"])
    cell = Lattice(model["cell"])
    if len(coords) != len(model["sites"]) or not np.isclose(cell.volume, 1):
        raise ValueError("invalid normalized cell")
    pairs = cell.get_all_distances(coords, coords)[np.triu_indices(len(coords), 1)]
    return np.concatenate([vector / np.sqrt(3), np.sort(pairs) / np.sqrt(max(len(pairs), 1))])


def diverse(items, *, limit=LIMIT):
    """Start at the original median-nearest metric, then use farthest first."""
    if limit < 1:
        raise ValueError("at least one geometry per group")
    items = sorted(items, key=lambda row: row[0])
    if len(items) <= 1:
        return items
    points = np.stack([v for _, v, _ in items])
    centre = int(np.argmin(np.linalg.norm(points - np.median(points, axis=0), axis=1)))
    feature = np.stack([descriptor(v, m) for _, v, m in items])
    if not np.isfinite(feature).all():
        raise ValueError("non-finite prototype geometry")
    selected = [centre]
    distance = np.full(len(items), np.inf)
    while len(selected) < limit:
        delta = np.linalg.norm(feature - feature[selected[-1]], axis=1)
        distance = np.minimum(distance, delta)
        nxt = int(np.argmax(distance))
        if distance[nxt] <= MINIMUM:
            break
        selected.append(nxt)
    return [items[i] for i in selected]


def extra(types, previous):
    result = []
    seen = set()
    for key, entries in sorted(types.items()):
        if not 16 <= key[0] <= 194:
            continue
        for i, (name, _, model) in enumerate(diverse(entries)):
            label = "alex-" + Path(name).stem
            if label in seen:
                raise ValueError("repeated model")
            seen.add(label)
            if label in previous:
                if i or previous[label] != dict(model, identifier=label):
                    raise ValueError("changed original centre")
                continue
            result.append(dict(model, identifier=label))
    if not previous.keys() <= seen:
        raise ValueError("unrecovered original centres")
    return result


def extract(source, base, output):
    previous = {}
    for name, expected in CENTRES.items():
        data = (base / name).read_bytes()
        if hashlib.sha256(data).hexdigest() != expected:
            raise ValueError("input prototype set changed")
        for model in json.loads(data)["models"]:
            if model["family"] in {"axial", "ortho"}:
                name = model["identifier"]
                if previous.setdefault(name, model) != model:
                    raise ValueError("inconsistent library overlap")
    types, total, omitted = alexandria.collect(source)
    models = extra(types, previous)
    if not models:
        raise ValueError("empty supplementary set")
    summary = dict(
        source=alexandria.SOURCE,
        edition=alexandria.EDITION,
        centres=CENTRES,
        excluded=len(previous),
        minimum=MINIMUM,
        limit=LIMIT,
        total=total,
        accepted=total - sum(omitted.values()),
        groups=len(types),
        eligible=len(models),
        counts=Counter(m["family"] + str(len(set(m["sites"]))) for m in models),
    )
    body = json.dumps(dict(summary=summary, models=models), allow_nan=False, separators=(",", ":"))
    with output.open("x") as out:
        out.write(body)
    print(summary, hashlib.sha256(body.encode()).hexdigest())


def libraries(path):
    """Return only supplementary geometry, using existing cell algorithms."""
    doc = json.loads(path.read_bytes())
    meta, models = doc["summary"], doc["models"]
    if (
        meta["source"] != alexandria.SOURCE
        or meta["edition"] != alexandria.EDITION
        or meta["centres"] != CENTRES
        or meta["minimum"] != MINIMUM
        or meta["limit"] != LIMIT
        or not models
        or len(models) != meta["eligible"]
        or len({m["identifier"] for m in models}) != len(models)
    ):
        raise ValueError("unexpected supplementary library")
    return blocks(models)


def blocks(models):
    """Build the same two metric indices after validating each source."""
    from collections import defaultdict
    from types import SimpleNamespace

    from pxrd.prototypes import cells, decorate, ortho

    axial = defaultdict(list)
    rect = defaultdict(list)
    for row in models:
        model = decorate.from_json(row)
        if model.family == "axial":
            axial[model.arity, cells.geometry(model)[0]].append(model)
        elif model.family == "ortho":
            rect[model.arity].append(model)
        else:
            raise ValueError("unexpected prototype symmetry")
    return (
        SimpleNamespace(
            proposals=cells.proposals,
            library={key: cells.Block.build(rows) for key, rows in sorted(axial.items())},
        ),
        SimpleNamespace(
            proposals=ortho.proposals,
            library={key: ortho.block(rows) for key, rows in sorted(rect.items())},
        ),
    )


def square_root(families):
    """Only the approximate intensity screen changes, after peak selection."""
    from functools import partial
    from types import SimpleNamespace

    return tuple(
        SimpleNamespace(proposals=partial(f.proposals, root=True), library=f.library)
        for f in families
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("source", type=Path)
    p.add_argument("base", type=Path)
    p.add_argument("output", type=Path)
    args = p.parse_args()
    extract(args.source, args.base, args.output)
