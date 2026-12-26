"""Second public archive sweep, conditioned only on fitted public N spectra.

Search the public records outside N and the same-metric AFLOW join. Gather
anonymous lattice nominations and, only after the independent transfer check,
projected proxy nominations. The output consists solely of public archive IDs.
"""

import argparse
import hashlib
import json
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import lightgbm as lgb
import numpy as np
import pxrd_cpu
import pxrd_response
from scipy.ndimage import gaussian_filter1d

from pxrd.expand.sparse import Pool as ChemPool
from pxrd.lattice.analogs import TOLERANCE
from pxrd.lattice.ensemble import elements
from pxrd.lattice.index import Atlas, probes
from pxrd.lattice.model import scores
from pxrd.lattice.proxies import Proxies, qualified
from pxrd.lattice.surrogate import shortlist
from pxrd.library import SYMBOL
from pxrd.refit import run
from pxrd.refit.contrast import backproject, needs_check, parents
from pxrd.refit.fit import Background
from pxrd.refit.flexible import Flexible, Response, from_record
from pxrd.refit.quantize import revise
from pxrd.refit.select import read


def budget(wide, projected):
    if not projected:
        return (12, 0) if wide else (2, 0)
    return (6, 26) if wide else (1, 3)


def interleave(options, n, taken=()):
    out = []
    seen = set(taken)
    if not n:
        return out
    for i in range(max((len(a) for a in options), default=0)):
        for option in options:
            if i < len(option):
                key = int(option[i])
                if key not in seen:
                    seen.add(key)
                    out.append(key)
                    if len(out) == n:
                        return out
    return out


def combined(folders, data):
    """Concatenate individual public indices without duplicating any geometry."""
    chunks, spans = [], []
    begin = offset = 0
    for folder in folders:
        with np.load(folder / "keys.npz") as f:
            ids = f["ids"]
        if not np.array_equal(ids, data["id"][begin : begin + len(ids)]):
            raise ValueError("public metadata or order has changed")
        block = Atlas(folder)
        if len(block.spans) != len(ids):
            raise ValueError("missing cells in public index")
        local = block.spans.copy()
        local[:, 0] += offset
        spans.append(local)
        chunks.append(block.data)
        begin += len(ids)
        offset += len(block.data)
    if begin != len(data):
        raise ValueError("incomplete public index")
    result = Atlas.__new__(Atlas)
    result.spans = np.vstack(spans)
    result.data = np.concatenate(chunks)
    return result


def nominations(rows, scan, fit, retain, limit):
    """Weighted projections of positive residuals with and without element closure."""
    if limit == 0:
        return []
    proxy_ids = proxy_lookup[rows]
    subset = proxy_ids[proxy_ids >= 0]
    if not len(subset):
        return []
    indices = projected.rows[subset]
    spans = projected.spans[subset]
    precision = 1.0 / scan.var
    factor = gaussian_filter1d(precision[::2], max(1, fit.shape.width / 0.0471))
    normalizer = pxrd_response.reliability(projected.data, spans, np.ascontiguousarray(factor, "f"))
    residuals = [
        (fit.rows, fit.mean),
        ((), scan.full.baseline(scan.y)),
        *parents(scan, fit),
    ]
    contrasts = np.stack([scan.y - m for _, m in residuals])
    obj = Background(precision)
    q = backproject(obj.project(contrasts) * obj.root, fit.shape).astype("f")
    groups = chem[indices]
    lists = []
    for vector, (hold, _) in zip(q, residuals):
        value = pxrd_cpu.dots(projected.data, spans, np.ascontiguousarray(vector)) / np.maximum(
            normalizer, 1e-6
        )
        order = np.argsort(-value, kind="stable")
        order = order[value[order] > 0]
        if not len(order):
            continue
        missing = retain.copy()
        for row in hold:
            z = run.db.execute("select formula from systems where id=?", (int(row) + 1,)).fetchone()
            missing = missing.difference(SYMBOL[i] for i in z[0])
        if missing:
            eligible = np.array(
                [g for g in np.unique(groups) if missing.issubset(pool.labels[g])], dtype="i"
            )
            closed = order[np.isin(groups[order], eligible)]
            if len(closed):
                lists.append(indices[closed[:limit]])
        lists.append(indices[order[:limit]])
    return lists


def worker(i):
    rows = pool[i]
    rows = rows[usable[rows]]
    if not len(rows):
        return [], 0, 0
    key = names[i]
    chosen = tuple(previous[key]["contrast_wls"])
    info = fits[key]
    level = info["levels"][len(chosen) - 1]
    if level["rows"] != previous[key]["original"]:
        raise ValueError("submitted depth changed")
    shape = Response(**info["contrast"]["shape"]) if "contrast" in info else from_record(level)
    scan = Flexible(observed[i], run.db)
    scan.counts = revise(scan.y, scan.counts)
    fit = scan.fit(chosen, shape)
    wide = needs_check(level) or fit.dev > 8501 * 1.09
    g, a = budget(wide, projected is not None)
    query = np.maximum(scan.y - 0.97 * (fit.mean - fit.background), 0)

    def rank(curve):
        d = atlas.describe(rows, probes(curve, shape, scan.counts))
        v = scores(model, d, arity[chem[rows]], len(supports[i]), shape)
        v[d[:, 0] == 0] = -np.inf
        ix = np.argsort(-v, kind="stable")[:g]
        return rows[ix[np.isfinite(v[ix])]]

    items = interleave([rank(query), rank(scan.y)], g)
    extra = nominations(rows, scan, fit, supports[i], g + a) if a else []
    second = interleave(extra, a, items)
    return items + second, len(second), int(wide)


def start():
    global model
    run.startup()
    model = lgb.Booster(model_file=str(model_path))


def select(a, *, observe=None):
    global names, observed, supports, fits, previous, model_path, atlas, usable
    global pool, arity, chem, projected, proxy_lookup
    started = time.monotonic()
    metadata = np.load(a.metadata, mmap_mode="r", allow_pickle=False)
    first = shortlist(a.folders, *a.profiles, expected=a.expected)
    with np.load(a.linked, allow_pickle=False) as links:
        if not np.array_equal(links["ids"], metadata["id"]):
            raise ValueError("wrong public AFLOW links")
        usable = links["dist"] >= TOLERANCE
    usable &= np.fromiter((v not in first for v in metadata["id"]), bool, len(metadata))
    passed = qualified(json.loads(a.check.read_text()))
    projected = None
    if passed:
        if a.proxies is None:
            raise ValueError("missing the validated proxy index")
        projected = Proxies(a.proxies, metadata)
        proxy_lookup = np.full(len(usable), -1, dtype="i")
        proxy_lookup[projected.rows] = np.arange(len(projected.rows))
        if not usable[projected.rows].all():
            raise ValueError("proxy nominated a previously selected structure")
    names, supports, observed = run.read(a.inputs)
    fits, previous = map(read, a.frozen)
    if set(names) != fits.keys() or set(names) != previous.keys():
        raise ValueError("input mismatch")
    unique, chem = np.unique(elements(metadata), return_inverse=True)
    chem = chem.ravel()
    labels = [frozenset(SYMBOL[n] for n in v.tobytes() if n) for v in unique]
    if not all(labels):
        raise ValueError("unexpected empty public chemical support")
    arity = np.array([len(s) for s in labels], "f")
    pool = ChemPool(chem, labels, supports)
    atlas = combined(a.folders, metadata)
    model_path = a.model
    stats = Counter()
    ids = set()
    with Pool(a.workers, initializer=start) as workers:
        for j, (picked, estimated, wide) in enumerate(workers.imap(worker, range(len(names))), 1):
            labels = tuple(metadata["id"][k].decode() for k in picked)
            ids.update(labels)
            if observe is not None:
                observe(names[j - 1], labels)
            stats.update(
                wide=wide,
                nonempty=int(bool(picked)),
                geometric=len(picked) - estimated,
                projected=estimated,
            )
            if j % 100 == 0:
                print(j, len(ids), dict(stats), round(time.monotonic() - started, 1), flush=True)
    if not ids or any(label.encode() in first for label in ids):
        raise ValueError("empty or duplicate archive request")
    blob = "\n".join(sorted(ids)).encode()
    with a.output.open("xb") as stream:
        stream.write(blob)
    print("IDs", len(ids), hashlib.sha256(blob).hexdigest(), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("metadata", type=Path)
    p.add_argument("linked", type=Path)
    p.add_argument("check", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--model", required=True, type=Path)
    p.add_argument("--profiles", required=True, nargs=2, type=Path)
    p.add_argument("--frozen", required=True, nargs=2, type=Path)
    p.add_argument("--folders", required=True, nargs="+", type=Path)
    p.add_argument("--inputs", type=Path, default=Path("pxrd-challenge/inputs"))
    p.add_argument("--proxies", type=Path)
    p.add_argument("--expected")
    p.add_argument("--workers", type=int, default=2)
    select(p.parse_args())
