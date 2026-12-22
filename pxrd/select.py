"""Translate patterns into discrete MP500 hypotheses. No access to target data."""

import json
from pathlib import Path

import numpy as np
from pymatgen.io.cif import CifWriter
from scipy.optimize import nnls

from pxrd.common import GRID, read_inputs
from pxrd.library import connect, eligible, get_structure, masks


def load_candidates(elements):
    bits = masks(elements)
    with np.load("index.npz") as index:
        keys = index["keys"]
        syms = [frozenset(s.split()) for s in index["syms"].tolist()]
    by_input = [[] for _ in elements]
    for j, s in enumerate(syms):
        mask = eligible(bits, s)
        while mask:
            bit = mask & -mask
            by_input[bit.bit_length() - 1].append(j)
            mask -= bit
    return keys, syms, by_input, np.load("library.npy", mmap_mode="r")


def normalized(x):
    return x / max(np.linalg.norm(x), 1.0e-8)


def pursuit(y, refs, sets, elements, second=False):
    """Nonnegative orthogonal matching pursuit with a soft element coverage prior."""
    y = normalized(y)
    picked = []
    missing = elements
    residual = y
    for _ in range(min(len(sets), 4)):
        similarity = refs @ residual
        coverage = np.array([len(s & missing) for s in sets])
        utility = similarity + 0.065 * coverage
        if not picked:
            utility += 0.18 * np.array([s == elements for s in sets])
        utility[picked] = -np.inf
        j = int(utility.argmax())
        if not picked and second and len(sets) > 1:
            utility[j] = -np.inf
            j = int(utility.argmax())
        if picked and (utility[j] < 0.225 or (coverage[j] == 0 and utility[j] < 0.30)):
            break
        picked.append(j)
        missing = missing - sets[j]
        fit = refs[picked].T
        weights, _ = nnls(fit, y)
        residual = y - fit @ weights
    return picked


def select_parts(parts, refs, sets, elements):
    """Match one unused crystal per component, processing high-energy slots first."""
    missing = elements
    picked = []
    for y in sorted(parts, key=np.linalg.norm, reverse=True):
        sim = refs @ normalized(y)
        sim += 0.065 * np.array([len(s & missing) for s in sets])
        if len(parts) == 1:
            sim += 0.18 * np.array([s == elements for s in sets])
        sim[picked] = -np.inf
        j = int(sim.argmax())
        missing = missing - sets[j]
        picked.append(j)
        if len(picked) == len(sets):
            break
    return picked


def write_submission(name, predictions):
    folder = Path("runs", name)
    (folder / "cifs").mkdir(parents=True, exist_ok=True)
    db = connect()
    manifest = {}
    written = set()
    for sid, row in predictions.items():
        assert 1 <= len(row) <= 4 and len(set(row)) == len(row)
        manifest[sid] = []
        for key in row:
            path = f"cifs/mp500_{key}.cif"
            if key not in written:
                CifWriter(get_structure(db, key)).write_file(folder / path)
                written.add(key)
            manifest[sid].append(path)
    (folder / "predictions.json").write_text(json.dumps(manifest, indent=2))


def run(method):
    ids, elements, y = read_inputs()
    keys, syms, pool, library = load_candidates(elements)
    print("candidate counts", np.percentile(list(map(len, pool)), [0, 50, 90, 100]), flush=True)
    if method != "pursuit":
        pred = np.load("xdec.npz" if method.startswith("xdec") else f"{method}.npz")
        assert ids == pred["ids"].tolist()
        grid, parts, prob = pred["grid"], pred["parts"], pred["prob"]
        assert np.isfinite(parts).all() and np.isfinite(prob).all()
    predictions, proposals = {}, {}
    for i, (sid, idx) in enumerate(zip(ids, pool)):
        if not idx:
            print("abstain (no eligible structure)", sid, flush=True)
            continue
        refs = library[idx]
        sets = [syms[j] for j in idx]

        def lookup(selected, idx=idx):
            return [int(keys[idx[j]]) for j in selected]

        if method == "pursuit":
            picked = pursuit(y[i], refs, sets, elements[i])
            alt = pursuit(y[i], refs, sets, elements[i], second=True)
            proposals[sid] = [lookup(picked)]
            # Rerank competing hypotheses when both can explain the same elements.
            if set(alt) != set(picked) and set.union(set(), *(sets[j] for j in alt)) == set.union(
                set(), *(sets[j] for j in picked)
            ):
                proposals[sid].append(lookup(alt))
        else:
            active = prob[i] >= (0.8 if method == "xdec" else 0.5)
            active[prob[i].argmax()] = True
            components = [
                np.interp(GRID, grid, v, left=0, right=0).astype("f") for v in parts[i][active]
            ]
            picked = select_parts(components, refs, sets, elements[i])
        predictions[sid] = lookup(picked)
    if proposals:
        Path("proposals.json").write_text(json.dumps(proposals))
    print("phase counts", np.bincount(list(map(len, predictions.values()))), flush=True)
    write_submission(method, predictions)


if __name__ == "__main__":
    import argparse

    parser = argparse.ArgumentParser()
    parser.add_argument("method", choices=["pursuit", "xdec", "xdec05", "phase", "combined"])
    run(parser.parse_args().method)
