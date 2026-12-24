"""Compare public intensity proxies on disjoint element systems.

A pass only permits use in the search for real public coordinates. Do not use
these averaged profiles as candidate structures in an exported solution.
"""

import argparse
import json
from pathlib import Path

import numpy as np
from pymatgen.core.molecule_structure_comparator import CovalentRadius
from scipy.spatial import cKDTree

from pxrd.lattice.analogs import load, save
from pxrd.lattice.public import basis
from pxrd.lattice.surrogate import atoms, fold, known, shortlist
from pxrd.library import SYMBOL

RADII = np.array([CovalentRadius.radius.get(s, 1.35) for s in SYMBOL])
ARMS = tuple((mode, count) for mode in ("relative", "radii") for count in (1, 3, 7))


def elements(data):
    return data["z"].copy().view("V" + str(data["z"].shape[1])).ravel()


def metric(rows, mode):
    lengths = np.log(rows["lengths_angles"][:, :3] * 1e10)
    cos = np.cos(rows["lengths_angles"][:, 3:])
    size = lengths.mean(1, keepdims=True)
    base = np.column_stack((lengths - size, cos))
    if mode == "relative":
        return base
    if mode != "radii":
        raise ValueError("unexpected metric")
    # Unused species have the same value for every member of the prototype.
    # A ten percent change of radius is comparable to one percent in shape.
    radii = np.log(RADII[rows["z"]])
    return np.column_stack([base, 0.20 * size, 0.1 * radii])


def assign(data, teachers, targets, mode, count):
    """Find up to k sites with the same prototype, preferring the same space group."""
    teachers = np.asarray(teachers, dtype=np.int64)
    targets = np.asarray(targets, dtype=np.int64)
    rows = data[np.r_[teachers, targets]]
    n = len(teachers)
    key = np.empty(len(rows), dtype=[("type", "i4"), ("counts", data.dtype["counts"])])
    key["type"] = rows["prototype"]
    key["counts"] = rows["counts"]
    _, labels = np.unique(key.view("V" + str(key.itemsize)), return_inverse=True)
    labels = labels.ravel()
    xyz = metric(rows, mode)
    order = np.argsort(labels, kind="stable")
    blocks = np.split(order, np.flatnonzero(np.diff(labels[order])) + 1)
    result = np.full((len(targets), count), -1, dtype="i")
    sg = rows["sg"]
    for block in blocks:
        if not len(block) or not key["type"][block[0]]:
            continue
        a = block[block < n]
        b = block[block >= n]
        if not len(a) or not len(b):
            continue
        for group in np.unique(sg[b]):
            allowed = a[sg[a] == group] if group else a
            if not len(allowed):
                allowed = a
            requests = b[sg[b] == group]
            k = min(count, len(allowed))
            _, nn = cKDTree(xyz[allowed]).query(xyz[requests], k=k)
            result[requests - n, :k] = teachers[allowed[nn.reshape(-1, k)]]
    return result


def divide(data, sources, pilot, phase, batch=None):
    """Disallow any chemistry overlap between public training and evaluation."""
    allowed = sorted(set(sources) | set(pilot))
    donors = {idx: pilot[idx] if idx in pilot else sources[idx] for idx in allowed}
    if phase == "tune":
        targets = [i for i in pilot if fold(data[i]) == 1]
        teachers = [i for i in allowed if fold(data[i]) >= 2]
        truth = pilot
    elif phase == "test":
        if not batch:
            raise ValueError("no new challenge-independent public archive records")
        targets = sorted(batch)
        held = set(elements(data[targets]).tolist())
        if not held.isdisjoint(elements(data[list(pilot)]).tolist()):
            raise ValueError("reused public element set")
        teachers = [k for k in allowed if data["z"][k].tobytes() not in held]
        truth = batch
    else:
        raise ValueError("unknown split")
    if not targets or not teachers:
        raise ValueError("empty part")
    if np.intersect1d(elements(data[targets]), elements(data[teachers])).size:
        raise ValueError("donor species overlap")
    return np.asarray(teachers), np.asarray(targets), donors, truth


def evaluate(data, teachers, targets, sources, actual, arms):
    import pxrd_cpu

    from pxrd.expand.precompute import init
    from pxrd.refit.profile import Shape, render

    init()
    shape = Shape(True, 0.08)

    def unit(x):
        return x / max(np.linalg.norm(x), 1e-12)

    cells = basis(data["lengths_angles"][targets])
    result = {}
    for mode in dict.fromkeys(m for m, _ in arms):
        votes = [n for m, n in arms if m == mode]
        idx = assign(data, teachers, targets, mode, max(votes))
        values = np.zeros((len(idx), len(votes)))
        for i, (target, links, cell) in enumerate(zip(targets, idx, cells)):
            if links[0] == -1:
                continue
            z = atoms(data[target]).tobytes()

            def profile(frac, z=z, cell=cell):
                lines = pxrd_cpu.bragg(z, frac, cell.tobytes(), 0.0)
                return unit(render(lines, shape, step=0.02))

            y = profile(actual[target])
            x = np.cumsum([profile(sources[k]) for k in links if k >= 0], axis=0)
            for j, k in enumerate(votes):
                values[i, j] = unit(x[min(k, len(x)) - 1]) @ y
        for n, col in zip(votes, values.T):
            result[f"{mode}-{n}"] = {
                "targets": len(idx),
                "matched": int((idx[:, 0] >= 0).sum()),
                "cos_ge_090": int((col >= 0.9).sum()),
                "cos_ge_099": int((col >= 0.99).sum()),
                "by_family": np.bincount(
                    data["library"][targets[col >= 0.9]], minlength=5
                ).tolist(),
            }
    return result


def fresh(data, pilot, ids):
    reserved = set(elements(data[list(pilot)]).tolist())
    return {
        val for val, z in zip(data["id"], data["z"]) if val in ids and z.tobytes() not in reserved
    }


def main(a):
    data = np.load(a.metadata, mmap_mode="r", allow_pickle=False)
    sources = load(a.bank / "linked.npz", data)
    pilot = load(a.bank / "pilot.npz", data)
    if a.phase == "tune":
        arms, batch = ARMS, None
    else:
        if not a.selection or not a.folders or not a.cache or not a.profiles:
            raise ValueError("provide registered public index, archive and tuned selection")
        selected = json.loads(a.selection.read_text())["winner"]
        arms = [arm for arm in ARMS if f"{arm[0]}-{arm[1]}" == selected]
        if len(arms) != 1:
            raise ValueError("unexpected ensemble arm")
        ids = shortlist(a.folders, *a.profiles, expected=a.expected)
        new = fresh(data, pilot, ids)
        batch, skipped = known(data, a.cache, new)
        print("new, skipped", len(new), dict(skipped), flush=True)
        save(a.bank / "later.npz", batch)
    teachers, targets, donors, truth = divide(data, sources, pilot, a.phase, batch)
    print("public donor, target", len(teachers), len(targets), flush=True)
    result = evaluate(data, teachers, targets, donors, truth, arms)
    winner = max(result, key=lambda k: result[k]["cos_ge_090"])
    info = {
        "phase": a.phase,
        "winner": winner,
        "teachers": len(teachers),
        "families": np.bincount(data["library"][targets], minlength=5).tolist(),
        "summary": result,
    }
    with a.report.open("x") as stream:
        print(json.dumps(info, indent=2), file=stream)
    print(json.dumps(info), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("metadata", type=Path)
    p.add_argument("bank", type=Path)
    p.add_argument("phase", choices=["tune", "test"])
    p.add_argument("report", type=Path)
    p.add_argument("--selection", type=Path)
    p.add_argument("--cache", type=Path)
    p.add_argument("--profiles", nargs=2, type=Path)
    p.add_argument("--folders", type=Path, nargs="+")
    p.add_argument("--expected")
    main(p.parse_args())
