"""Transfer fractional sites between AFLOW records of the same anonymous type.

Use the result only to prioritize obtaining real coordinates. Quantify the
approximation on publicly known structures, grouped by unordered element set.
"""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
from scipy.spatial import cKDTree

from pxrd.lattice.acquire import decode, iterate, selected
from pxrd.lattice.public import Z, basis


def atoms(row):
    return np.repeat(row["z"], row["counts"].astype(int))


def assignment(row, record):
    z, frac, cell = decode(record, dict.fromkeys(Z, 1))
    source = np.frombuffer(z, "u1")
    expected = atoms(row)
    # NOMAD may give the same atoms in a different species order.
    i = np.argsort(source, kind="stable")
    j = np.argsort(expected, kind="stable")
    if not len(j) or not np.array_equal(source[i], expected[j]):
        raise ValueError("composition changed")
    lattice = np.frombuffer(cell, "<f8").reshape(3, 3)
    other = basis(row["lengths_angles"][None])[0]
    if not np.allclose(lattice @ lattice.T, other @ other.T, rtol=1e-6, atol=1e-6):
        raise ValueError("cell setting changed")
    f = np.empty((len(j), 3), "<f8")
    f[j] = np.frombuffer(frac, "<f8").reshape(-1, 3)[i]
    return f.tobytes()


def known(data, cache, ids):
    """Load just a deterministic set, irrespective of which batches were cached."""
    lookup = {x: n for n, x in enumerate(data["id"]) if x in ids}
    if len(lookup) != len(ids):
        raise ValueError("shortlist and metadata do not agree")
    stats = Counter()
    valid = {}
    for record in iterate(cache):
        idx = lookup.pop(record["entry_id"].encode(), None)
        if idx is None:
            continue
        try:
            valid[idx] = assignment(data[idx], record)
        except (KeyError, ValueError, TypeError, np.linalg.LinAlgError) as exc:
            stats[str(exc)] += 1
    if lookup:
        raise ValueError("shortlisted archive missing")
    return dict(sorted(valid.items())), stats


def fold(row):
    return int.from_bytes(hashlib.sha256(row["z"].tobytes()).digest()[:4], "big") % 5


def neighbors(data, teachers, targets, symmetry=True):
    """Match by prototype, element counts in AFLOW order and normalized metric.

    Prefer the same space group when at least one such donor exists. Do not
    exclude a transfer due to a slight symmetry change on relaxation.
    """
    teachers = np.asarray(teachers, dtype=np.int64)
    targets = np.asarray(targets, dtype=np.int64)
    keys = np.empty(len(data), dtype=[("type", "i4"), ("counts", data.dtype["counts"])])
    keys["type"], keys["counts"] = data["prototype"], data["counts"]
    _, index = np.unique(keys.view("V" + str(keys.itemsize)), return_inverse=True)
    index = index.ravel()
    # The same cell up to isotropic changes of lattice constant.
    metric = np.empty_like(data["lengths_angles"])
    lengths = np.log(data["lengths_angles"][:, :3])
    metric[:, :3] = lengths - lengths.mean(1, keepdims=True)
    metric[:, 3:] = np.cos(data["lengths_angles"][:, 3:])
    sources = {}
    for i in teachers:
        if keys["type"][i]:
            sources.setdefault(index[i], []).append(i)
    out = np.full(len(targets), -1, np.int64)
    order = np.argsort(index[targets], kind="stable")
    groups, starts = np.unique(index[targets][order], return_index=True)
    for key, part in zip(groups, np.split(order, starts[1:])):
        if key not in sources:
            continue
        a = np.asarray(sources[key])
        b = targets[part]
        out[part] = a[cKDTree(metric[a]).query(metric[b])[1]]
        if not symmetry or len(a) < 2:
            continue
        sg = data["sg"]
        for number in np.intersect1d(sg[a], sg[b]):
            if not number:
                continue
            subset = a[sg[a] == number]
            loc = sg[b] == number
            out[part[loc]] = subset[cKDTree(metric[subset]).query(metric[b[loc]])[1]]
    return out


def similarity(z, actual, proposal, cell):
    import pxrd_cpu

    from pxrd.refit.profile import Shape, render

    def curve(f):
        return render(pxrd_cpu.bragg(z, f, cell, 0.0), Shape(True, 0.08), step=0.02)

    a = curve(actual)
    b = curve(proposal)
    return float(a @ b / max(np.linalg.norm(a) * np.linalg.norm(b), 1e-24))


def inspect(data, coords, phase):
    from pxrd.expand.precompute import init

    init()
    indices = np.asarray(list(coords), dtype=int)
    split = np.asarray([fold(data[k]) for k in indices])
    # Keep folds 0 and 1 out of the reference library, even for the final check.
    teachers = indices[split >= 2]
    targets = indices[split == (0 if phase == "test" else 1)]
    if not len(teachers) or not len(targets):
        raise ValueError("empty training or holdout split")
    links = neighbors(data, teachers, targets)
    cells = basis(data["lengths_angles"][targets])
    cosines = {}
    for k, neighbor, cell in zip(targets, links, cells):
        if neighbor < 0:
            continue
        if fold(data[neighbor]) < 2:
            raise AssertionError("donor from holdout")
        cosines[k] = similarity(
            atoms(data[k]).tobytes(), coords[k], coords[neighbor], cell.tobytes()
        )

    def report(subset):
        values = np.array([cosines[k] for k in subset if k in cosines])
        return {
            "all": len(subset),
            "matched": len(values),
            "cos_ge_090": int((values >= 0.90).sum()),
            "cos_ge_099": int((values >= 0.99).sum()),
            "percentiles": np.round(np.percentile(values, [10, 25, 50, 75, 90]), 6).tolist()
            if len(values)
            else [],
        }

    summary = {"teachers": len(teachers), "phase": phase, "all": report(targets)}
    labels = data["library"][targets]
    for family in np.unique(labels):
        summary[f"lib{family}"] = report(targets[labels == family])
    return summary


def shortlist(folders, fits, predictions, pilot=False, expected=None):
    if pilot:
        # Deterministic early collection. No later page or new batch can enter the check.
        ids = selected(folders[:10], 94, -1e8, True, [fits, predictions], 6)
    else:
        ids = selected(folders, 160, -np.inf, True, [fits, predictions], 10)
    digest = hashlib.sha256("\n".join(ids).encode()).hexdigest()
    if expected and digest != expected:
        raise ValueError("unexpected archive shortlist")
    print("IDs", len(ids), digest, flush=True)
    return {i.encode() for i in ids}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("data", type=Path)
    p.add_argument("cache", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("predictions", type=Path)
    p.add_argument("phase", choices=["tune", "test"])
    p.add_argument("folders", type=Path, nargs="+")
    p.add_argument("--expected")
    args = p.parse_args()
    metadata = np.load(args.data, allow_pickle=False, mmap_mode="r")
    ids = shortlist(args.folders, args.fits, args.predictions, pilot=True, expected=args.expected)
    coords, rejected = known(metadata, args.cache, ids)
    print("usable", len(coords), "rejected", dict(rejected), flush=True)
    print(json.dumps(inspect(metadata, coords, args.phase), indent=2))
