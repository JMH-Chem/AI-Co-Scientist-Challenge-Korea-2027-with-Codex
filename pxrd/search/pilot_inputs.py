"""Factor path ordering, base values and weak-peak values in the pilot training set.

Only the two training arrays and the registered booster fingerprints are used.
Top-eight discrepancies on a common training input are sensitivity diagnostics.
"""

import argparse
from itertools import product
from pathlib import Path

import numpy as np

from pxrd.search import pilot_cross as pilot
from pxrd.search.ranking import BASE, WEAK

ARRAYS = {
    "current": "9cd6ace2fee851b53f356e2fcd86b9c890fcbc35775a2da258d4c579262094fe",
    "prior": "25b0e19f876f86a27fd79f2eb19d553890d0d38e5846c57cc563be3edbe50ebf",
}
EXPECTED = {
    "000": "6ce42c7894c2a7c17b40847fa53e035b24794c79322cb292eaa2cc0db88319a5",
    "111": "d2ec544b3a6eb67cd59e9f7e2613fe2bea66bc5fd24a1ad5bfe6bbe86361aa4b",
}


def correspondence(first, second):
    """Return the index of each row from first in second."""
    _, a, sizes, p = first
    _, b, other, q = second
    if not np.array_equal(sizes, other) or sum(sizes) != len(a) or len(a) != len(b):
        raise ValueError("unmatched group boundaries")
    groups = np.repeat(np.arange(len(sizes)), sizes)
    left = list(map(tuple, np.column_stack([groups, p])))
    lookup = {tuple(r): i for i, r in enumerate(np.column_stack([groups, q]))}
    if len(set(left)) != len(left) or set(left) != lookup.keys():
        raise ValueError("unmatched path set")
    permutation = np.asarray([lookup[k] for k in left])
    if not np.array_equal(a, b[permutation]):
        raise ValueError("path labels changed")
    return permutation


def exchange(tables):
    """Indices in each key name specify order, base feature source, weak feature source."""
    links = {}
    for i in (0, 1):
        links[i, i] = np.arange(len(tables[i][0]))
        links[i, 1 - i] = correspondence(tables[i], tables[1 - i])
    for order, base, weak in product((0, 1), repeat=3):
        _, y, group, path = tables[order]
        features = np.column_stack(
            (
                tables[base][0][links[order, base], : len(BASE)],
                tables[weak][0][links[order, weak], len(BASE) :],
            )
        )
        yield f"{order}{base}{weak}", (features, y, group, path)


def mixed(table):
    _, y, sizes, _ = table
    boundaries = np.cumsum(sizes)[:-1]
    keep = np.array([v.min() != v.max() for v in np.split(y, boundaries)])
    rows = np.repeat(keep, sizes)
    return tuple(value[keep if i == 2 else rows] for i, value in enumerate(table))


def selections(scores, sizes):
    if len(scores) != sum(sizes) or not np.isfinite(scores).all():
        raise ValueError("incomplete scores")
    return [
        frozenset(np.argsort(-s, kind="stable")[:8])
        for s in np.split(scores, np.cumsum(sizes)[:-1])
    ]


def contrasts(models, choices):
    output = {}
    for i, name in enumerate(("order", "base", "weak")):
        pairs = []
        for left in models:
            if left[i] == "0":
                right = left[:i] + "1" + left[i + 1 :]
                n = sum(a != b for a, b in zip(choices[left], choices[right], strict=True))
                if models[left] == models[right] and n:
                    raise ValueError("different scoring for the same model")
                pairs.append(
                    dict(first=left, second=right, same=models[left] == models[right], changed=n)
                )
        output[name] = pairs
    return output


def analyze(folder):
    pilot.environment()
    for name, pin in ARRAYS.items():
        if pilot.fingerprint((folder / (name + ".npz")).read_bytes()) != pin:
            raise ValueError("unregistered pilot matrix")
    tables = tuple(pilot.matrix(folder, name) for name in ARRAYS)
    left, right = map(mixed, tables)
    x, _, size, _ = left
    models, choices = {}, {}
    for key, table in exchange(tables):
        booster = pilot.model(table).model.booster_
        models[key] = pilot.fingerprint(booster.model_to_string().encode())
        if key in EXPECTED and models[key] != EXPECTED[key]:
            raise ValueError("original model did not reproduce")
        choices[key] = selections(booster.predict(x, num_threads=1), size)
    return dict(
        matrices=ARRAYS,
        groups=len(size),
        eligible=int(np.sum(size > 8)),
        columns=BASE + WEAK,
        mixed=pilot.aligned(left, right),
        models=models,
        changes=contrasts(models, choices),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("folder", type=Path)
    args = parser.parse_args()
    pilot.write(args.folder / "training-only.json", analyze(args.folder))
