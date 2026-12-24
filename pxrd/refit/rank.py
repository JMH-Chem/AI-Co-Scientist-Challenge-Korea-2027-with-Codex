"""Profile-likelihood rescoring. All finalists are judged on the initial 0.01° grid."""

import numpy as np
from scipy.ndimage import gaussian_filter1d

from pxrd.refit.fit import normalized
from pxrd.refit.retrieve import state_for
from pxrd.search.beam import fit


def eligible(rows, cat):
    """Prefer full coverage within a depth, without assuming a particular count."""
    states = [state_for(r, cat.symbols, cat.elements) for r in rows]
    minimum = min(s.missing for s in states)
    return [s.rows for s in states if s.missing == minimum]


def screen(scan, cat, layers, shape):
    """Rank with measurement-based fixed variances before the Poisson refit."""
    ids = sorted({r for level in layers for row in level for r in row})
    cat.learn(ids)
    groups = [eligible(layer, cat) for layer in layers]
    ids = sorted({r for level in groups for row in level for r in row})
    refs = {}
    for k in range(0, len(ids), 64):
        keys = ids[k : k + 64]
        x = scan.design(keys, shape)
        refs.update(zip(keys, normalized(scan.full.project(x)).astype("f")))
    levels = []
    for group in groups:
        q = normalized(scan.whiten).astype("f")
        ranked = fit(group, group[0], q, refs, cat.symbols, cat.elements)
        ranked.sort(key=lambda s: (s.loss, s.rows))
        levels.append(ranked)
    return levels


def details(scan, cat, best, next_dev):
    labels = [cat.symbols[r] for r in best.rows]
    exclusive = [len(x.difference(*(labels[:j] + labels[j + 1 :]))) for j, x in enumerate(labels)]
    union = frozenset.union(*labels)
    n = len(best.rows)
    noise = max(0.25 / scan.counts, 1e-6)
    residual = (scan.y - best.mean) * np.sqrt(scan.counts / np.maximum(best.mean, noise))
    filtered = gaussian_filter1d(residual, max(1.0, best.shape.width / 0.02355))
    filtered *= np.sqrt(max(1.0, best.shape.width / 0.02355) * 2 * np.sqrt(np.pi))
    r = best.amplitudes
    return {
        "rows": best.rows,
        "active": best.active,
        "width": best.shape.width,
        "split": best.shape.split,
        **({"alpha": best.shape.alpha} if hasattr(best.shape, "alpha") else {}),
        "dev": best.dev,
        "energy": best.energy,
        "gap": float(next_dev - best.dev) if next_dev is not None else None,
        "height": r.tolist(),
        "drop": best.drop.tolist(),
        "min_height": float(r.min() / max(r.max(), 1.0e-8)),
        "balance": float(r.sum() / max(n * r.max(), 1.0e-8)),
        "missing": len(cat.elements - union),
        "overlap": sum(map(len, labels)) - len(union),
        "min_elements": min(map(len, labels)),
        "max_elements": max(map(len, labels)),
        "novel": min(exclusive),
        "redundant": exclusive.count(0),
        "positive": float(filtered.max()),
        "negative": float(-filtered.min()),
        "tails": float(np.mean(np.abs(filtered) > 4.0)),
        "baseline": float(np.median(best.background)),
    }


def rerank(scan, cat, layers, initial, short=10):
    """Share a width estimate across depths. Re-optimize per leading mixture."""
    if not layers or any(not layer for layer in layers):
        raise ValueError("no searchable layers")
    pilot = min((level[0] for level in layers), key=lambda r: -scan.linear(r, initial))
    shape = scan.refine(pilot, initial)
    levels = screen(scan, cat, layers, shape)
    output = []
    for level in levels:
        # A positive solution is preferable when comparing a given count.
        # An inactive solution survives only if no such solution was found.
        proposals = [scan.fit(s.rows, shape) for s in level[:short]]

        def key(p):
            return (not p.active, p.dev, p.rows)

        proposals.sort(key=key)
        winner = proposals[0]
        local = scan.refine(winner.rows, shape)
        refined = scan.fit(winner.rows, local)
        if key(refined) < key(winner):
            proposals[0] = refined
        top = proposals[0]
        gap = proposals[1].dev if len(proposals) >= 2 and proposals[1].active else None
        row = details(scan, cat, top, gap)
        row["wls"] = level[0].rows
        row["alternatives"] = len(level)
        output.append(row)
    return output


def summarize(scan, cat, levels):
    return {
        "elements": len(cat.elements),
        "candidates": len(cat.ids),
        "counts": scan.counts,
        "median": float(np.median(scan.y)),
        "signal": scan.energy * scan.counts,
        "levels": levels,
    }
