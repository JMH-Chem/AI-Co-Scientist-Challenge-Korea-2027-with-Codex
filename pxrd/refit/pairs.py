"""Release two weak phases, project off the stronger components, and find pairs.

Each proposed pair has to explain the remaining observed elements as a union.
Only an input trace, public structures and earlier input-only predictions are used.
"""

import argparse
import json
import time
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d

from pxrd.expand.sparse import load
from pxrd.refit import run
from pxrd.refit.contrast import backproject, fixed_ranking, robust_cost
from pxrd.refit.fit import Background, normalized
from pxrd.refit.flexible import Flexible, Response, prior
from pxrd.refit.quantize import revise
from pxrd.refit.rank import eligible
from pxrd.refit.retrieve import Catalogue
from pxrd.refit.select import read
from pxrd.search.beam import leaders


def independent(rows):
    """Right singular vectors spanning the fitted nuisance terms."""
    if not len(rows):
        return None
    _, s, v = np.linalg.svd(normalized(rows), full_matrices=False)
    return v[s > 1e-5]


class Residual:
    """Hold reliable co-phases and remove their amplitudes and instrumental derivatives."""

    def __init__(self, scan, held, shape):
        self.scan = scan
        self.held = held
        self.shape = shape
        if held:
            fit = scan.fit(held, shape)
            mean = fit.mean
            design = scan.design(held, shape)
            amp = fit.amplitudes / np.maximum(design.max(axis=1), 1e-12)
            pulse = amp @ design
            wide = scan.design(held, shape._replace(width=shape.width * 1.007))
            thin = scan.design(held, shape._replace(width=shape.width * 0.993))
            extra = [amp @ (wide - thin), np.gradient(pulse)]
            if shape.split:
                extra.append(amp @ (scan.design(held, shape._replace(alpha=0.85)) - design))
            nuisance = np.vstack([design, extra])
        else:
            mean = scan.full.baseline(scan.y)
            pulse = np.zeros_like(mean)
            nuisance = []
        # Measured variance alone attenuates new lines. The co-phase model
        # alone can overemphasize spikes where the background is close to zero.
        self.weights = 1.0 / np.maximum(
            0.6 * mean + 0.4 * scan.var + scan.counts * (0.018 * pulse) ** 2,
            max(0.6 / scan.counts, 0.0005),
        )
        self.bg = Background(self.weights)
        self.nuisance = independent(self.bg.project(nuisance)) if len(nuisance) else None
        self.target = self.project(scan.y)

    def project(self, values):
        x = self.bg.project(values)
        if self.nuisance is not None:
            x -= (x @ self.nuisance.T) @ self.nuisance
        return x

    def features(self, keys):
        stack = []
        for i in range(0, len(keys), 40):
            y = self.scan.design(keys[i : i + 40], self.shape)
            stack.append(normalized(self.project(y)).astype("f"))
        return np.concatenate(stack, axis=0)

    def search(self, cat, query, norm):
        probes = backproject(np.asarray(query) * self.bg.root, self.shape)
        scores = cat.project(probes) / norm
        if self.held:
            scores[:, np.searchsorted(cat.ids, self.held)] = -np.inf
        return scores


def nominations(values, groups, limit=64, per_group=4):
    """Retain high scores and diverse chemical supports for the first new phase."""
    if not len(values):
        return []
    take = leaders(values, limit * 10)
    take = take[np.lexsort((take, -values[take]))]
    kept = []
    counts = Counter()
    for i in take:
        if values[i] <= 0:
            break
        if counts[groups[i]] < per_group or len(kept) < limit // 3:
            kept.append(int(i))
            counts[groups[i]] += 1
        if len(kept) >= limit:
            break
    return kept


def best_pairs(x, edges, query, limit):
    """Exact two-variable nonnegative fit after projecting out the parent.

    The columns are normalized. Exclude solutions lying on a lower-order face.
    """
    if not edges:
        return []
    ids = np.array(sorted(edges), dtype=np.intp)
    corr = x @ query
    score = np.empty(len(ids))
    for offset in range(0, len(ids), 128):
        a, b = ids[offset : offset + 128].T
        rho = np.einsum("ij,ij->i", x[a], x[b]).astype(float)
        p, q = corr[a], corr[b]
        den = 1.0 - rho * rho
        u, v = p - rho * q, q - rho * p
        valid = (u > 0) & (v > 0) & (den > 1.0e-6)
        score[offset : offset + len(a)] = np.where(
            valid, (u * p + v * q) / np.maximum(1.0e-6, den), -np.inf
        )
    return [
        tuple(map(int, ids[i]))
        for i in np.argsort(-score, kind="stable")[:limit]
        if np.isfinite(score[i])
    ]


def release(scan, cat, fit, cap=36):
    if len(fit.rows) < 2:
        return []
    # The two least conditionally significant columns need not be the
    # two smallest peaks if their diffraction traces overlap.
    weak = np.argsort(fit.drop, kind="stable")[:2]
    released = tuple(fit.rows[j] for j in weak)
    held = tuple(r for r in fit.rows if r not in released)
    model = Residual(scan, held, fit.shape)
    missing = cat.elements.difference(*(cat.symbols[r] for r in held))
    w = gaussian_filter1d(model.weights, max(1.0, fit.shape.width / 0.02355))[::2]
    norm = cat.norm(w)
    raw = model.target
    clipped = np.clip(raw, -7.0 / np.sqrt(scan.counts), 7.0 / np.sqrt(scan.counts))
    views = model.search(cat, [raw, clipped], norm)
    score = (views / np.maximum(views.max(axis=1, keepdims=True), 1.0e-12)).max(axis=0)
    candidates = set(nominations(score, cat.sets.lookup))
    if missing:
        # For each unaccounted-for element explicitly try carriers, even when
        # the global ranking is dominated by strong peaks from the other phase.
        for symbol in sorted(missing):
            local = np.flatnonzero(cat.sets.coverage({symbol}))
            for i in local[leaders(score[local], 6)]:
                if score[i] > 0:
                    candidates.add(int(i))
    keys = (
        sorted(set(cat.ids[list(candidates)].tolist()) | set(released))
        if candidates
        else sorted(released)
    )
    cat.learn(keys)
    x = model.features(keys)
    merit = x @ raw
    groups = cat.bank.groups[keys]
    seeds = set(nominations(merit, groups, 14, 3))
    seeds.update(keys.index(r) for r in released)
    anchor = np.array(sorted(seeds))
    residual = raw - np.maximum(merit[anchor], 0)[:, None] * x[anchor]
    columns = model.search(cat, residual, norm)
    proposals = set()
    for j, column in zip(anchor, columns):
        key = keys[j]
        needed = missing - cat.symbols[key]
        column[np.searchsorted(cat.ids, key)] = -np.inf
        ok = (
            np.flatnonzero(cat.sets.coverage(needed) == len(needed))
            if needed
            else np.arange(len(column))
        )
        for ix in ok[leaders(column[ok], 16)]:
            if column[ix] > 0:
                proposals.add(tuple(sorted((key, int(cat.ids[ix])))))
    # Also test jointly strong seeds with complete support. Opposite-signed
    # cross-correlations can make such pairs hard to find sequentially.
    for i in anchor:
        for j in range(len(keys)):
            if i != j and missing <= cat.symbols[keys[i]] | cat.symbols[keys[j]]:
                proposals.add(tuple(sorted((keys[i], keys[j]))))
    if not proposals:
        return []
    more = sorted({r for pair in proposals for r in pair} - set(keys))
    if more:
        cat.learn(more)
        x = np.vstack((x, model.features(more)))
        keys.extend(more)
    positions = {r: i for i, r in enumerate(keys)}
    edges = {(positions[a], positions[b]) for a, b in proposals}
    pairs = best_pairs(x, edges, raw, cap)
    return [tuple(sorted((*held, keys[i], keys[j]))) for i, j in pairs]


ARMS = (
    "f",
    "joint_wls",
    "joint_likelihood",
    "joint_huber",
    "joint_constrained",
    "joint_predictive",
)


def predictive_cost(scan, trial):
    """Approximate leave-one-window-out loss for linear nuisance coefficients.

    On the last Fisher step hold the spline knots locally fixed. The hat
    matrix of the remaining positive columns gives the displacement in the
    fit on removal of an entire 0.5 degree window.
    """
    x = scan.design(trial.rows, trial.shape)
    weights = scan.counts / np.maximum(trial.mean, 0.3 / scan.counts)
    bg = Background(weights)
    design = bg.project(x)
    residual = (scan.y - trial.mean) * bg.root
    # Window deletion via the low-rank inverse identity, without an
    # 8501 x 8501 hat matrix. Merge the last angle with its final window.
    blocks = 170
    by_window = design[:, :-1].reshape(len(x), blocks, 50)
    inner = np.einsum("ibj,kbj->bik", by_window, by_window)
    inner[-1] += np.outer(design[:, -1], design[:, -1])
    g = np.einsum("ibj,bj->bi", by_window, residual[:-1].reshape(blocks, 50))
    g[-1] += residual[-1] * design[:, -1]
    gram = design @ design.T
    ridge = np.diag(np.maximum(1e-10, 0.002 * np.diag(gram)))
    adjustment = np.linalg.solve(gram + ridge - inner, g[:, :, None])[:, :, 0]
    penalty = 2 * np.sum(g * adjustment) + np.einsum("bi,bij,bj", adjustment, inner, adjustment)
    return float(trial.dev + prior(trial.shape) + penalty)


def bounded_shape(shape):
    # A separate sensitivity check uses the nominal zero and tail fraction.
    return Response(shape.split, shape.width, alpha=shape.alpha)


def select(scan, groups, shape, previous, limit=14, wls_only=False):
    ranking = fixed_ranking(scan, groups, shape)
    ordered = list(dict.fromkeys([previous, *ranking[:limit]]))
    fitted = [scan.fit(row, shape) for row in ordered]
    good = [q for q in fitted if q.active]
    if not good:
        return dict.fromkeys(ARMS, previous)

    if wls_only:
        return dict(f=previous, joint_wls=ranking[0])

    def merit(q):
        return q.dev + prior(q.shape), q.rows

    for item in sorted(good, key=merit)[:4]:
        q = scan.polish(item.rows, shape, steps=2)
        if q.active and merit(q) < merit(item):
            good[good.index(item)] = q
    narrow = [scan.fit(q.rows, bounded_shape(q.shape)) for q in good]
    narrow = [q for q in narrow if q.active] or good
    final = sorted(good, key=merit)[:7]
    return dict(
        f=previous,
        joint_wls=ranking[0],
        joint_likelihood=final[0].rows,
        joint_huber=min(good, key=lambda q: robust_cost(scan, q)).rows,
        joint_constrained=min(narrow, key=merit).rows,
        joint_predictive=min(final, key=lambda q: (predictive_cost(scan, q), q.rows)).rows,
    )


def update(scan, cat, record, picks, wls_only=False):
    previous = tuple(picks["contrast_wls"])
    layer = len(previous) - 1
    if not 0 <= layer < 4 or len(previous) != len(set(previous)):
        raise ValueError("invalid phase assignment")
    if (
        picks["original"] != record["levels"][layer]["rows"]
        or list(previous) not in record["shortlist"][layer]
    ):
        raise ValueError("inconsistent earlier predictions")
    fixed = dict.fromkeys(ARMS, previous)
    if "contrast" not in record or record["levels"][layer]["missing"]:
        return record, fixed
    info = record["contrast"]
    if info["depth"] != len(previous):
        raise ValueError("different phase count")
    retained = [tuple(r) for r in record["shortlist"][layer]]
    cat.learn(sorted({r for group in retained for r in group}))
    valid = eligible(retained, cat)
    if previous not in valid:
        raise ValueError("previous prediction fails chemical coverage")
    corrected = Response(**info["shape"])
    fit = scan.polish(previous, corrected, steps=2)
    additions = sorted(set(release(scan, cat, fit)) - set(retained))
    if any(
        len(item) != len(previous)
        or len(set(item)) != len(item)
        or frozenset.union(*(cat.symbols[k] for k in item)) != cat.elements
        for item in additions
    ):
        raise ValueError("invalid chemical support in paired search")
    choices = select(scan, valid + additions, fit.shape, previous, wls_only=wls_only)
    record["shortlist"][layer].extend(additions)
    record["joint"] = {
        "added": len(additions),
        "depth": len(previous),
        "shape": fit.shape._asdict(),
    }
    return record, choices


def worker(i):
    key = ids[i]
    scan = Flexible(y[i], run.db)
    scan.counts = revise(y[i], scan.counts)
    rows = pool[i]
    cat = Catalogue(bank, rows, pool.sets(i, rows, bank), elements[i])
    log, selection = update(scan, cat, logs[key], picks[key], wls_only=wls_only)
    if wls_only:
        selection = {k: selection[k] for k in ("f", "joint_wls")}
    return key, log, selection


def main(a):
    global ids, y, elements, logs, picks, pool, bank, wls_only
    wls_only = a.wls_only
    ids, elements, y = run.read(a.inputs)
    logs, picks = map(read, (a.fits, a.predictions))
    if set(ids) != logs.keys() or set(ids) != picks.keys():
        raise ValueError("unmatched measurements")
    _, _, pool, bank = load(elements)
    start = time.monotonic()
    stats = Counter()
    with (
        a.output.open("x") as out,
        a.choices.open("x") as pred,
        Pool(a.workers, initializer=run.startup) as workers,
    ):
        for j, (key, log, selection) in enumerate(workers.imap(worker, range(len(ids))), 1):
            for stream, info in ((out, log), (pred, selection)):
                print(json.dumps([key, info], allow_nan=False, separators=(",", ":")), file=stream)
            stats.update(examined=int("joint" in log), added=log.get("joint", {}).get("added", 0))
            for name, row in selection.items():
                stats[name] += int(row != selection["f"])
            if j in (1, 10, len(ids)) or j % 100 == 0:
                out.flush()
                pred.flush()
                print(j, dict(stats), round(time.monotonic() - start, 1), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("fits", type=Path)
    p.add_argument("predictions", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("choices", type=Path)
    p.add_argument("--workers", type=int, default=2)
    p.add_argument("--wls-only", action="store_true")
    main(p.parse_args())
