"""Expand substitution coverage using co-occurrence in public chemical systems.

For each element, its contexts are the *other* species of public cells that
contain it. Only donors remaining after the fixed exclusion mask contribute.
Neither a phase label nor a predicted representative enters this statistic.
"""

import numpy as np
from scipy.sparse import csr_matrix

from pxrd.library import SYMBOL
from pxrd.prototypes import substitute
from pxrd.refit.strain import Conditional


def similarity(groups, sizes):
    """Cosine of log-weighted context incidence, with common contexts downweighted."""
    codes = {}
    ix = []
    columns = []
    values = []
    for group, code in groups.items():
        if not 2 <= len(group) <= 5 or sizes[code] <= 0:
            continue
        if len(set(group)) != len(group) or tuple(sorted(group)) != group:
            raise ValueError("malformed public chemical support")
        value = np.sqrt(np.log1p(sizes[code]) / (len(group) - 1))
        for j, element in enumerate(group):
            others = group[:j] + group[j + 1 :]
            ix.append(element)
            columns.append(codes.setdefault(others, len(codes)))
            values.append(value)
    n = len(SYMBOL)
    if not values:
        return np.zeros((n, n))
    freq = np.bincount(columns)
    idf = 1 + np.log(n / (1 + freq))
    X = csr_matrix((np.asarray(values) * idf[columns], (ix, columns)), shape=(n, len(freq)))
    gram = (X @ X.T).toarray()
    norms = np.sqrt(np.maximum(np.diag(gram), 1e-12))
    return np.clip(gram / norms[:, None] / norms[None], 0, 1)


def substitutions(target, groups, sizes, affinity, limit=18):
    """Try source systems outside the restricted periodic-table shortlist."""
    initial = {(row, old, new) for row, old, new, _ in substitute.replacements(target, groups)}
    target = frozenset(target)
    for new in sorted(target):
        _, metal, _, chi = substitute.chemistry(new)
        alternatives = []
        for old in range(1, 95):
            if old in target:
                continue
            code = groups.get(tuple(sorted((target - {new}) | {old})))
            if code is None or not sizes[code] or (code, old, new) in initial:
                continue
            _, old_metal, _, other = substitute.chemistry(old)
            radius = abs(np.log(substitute.RADIUS[new] / substitute.RADIUS[old]))
            if radius > 0.65:
                continue
            delta = abs(chi - other) if np.isfinite(chi + other) else 0.6
            cost = (
                radius / 0.17
                + delta / 0.60
                + 0.5 * (metal != old_metal)
                + 3.0 * (1 - affinity[new, old])
            )
            alternatives.append((float(cost), old, code))
        for cost, old, code in sorted(alternatives)[:limit]:
            yield code, old, new, cost


def initialize():
    global occupancy, connections
    occupancy = np.diff(substitute.stops)
    connections = similarity(substitute.codes, occupancy)


def variants(target, groups):
    return substitutions(target, groups, occupancy, connections)


def search(scan, parents, shape, elements):
    co = Conditional(scan, parents, shape)
    target = sorted(SYMBOL.index(s) for s in elements)
    broad = [
        trial
        for spec, scale in substitute.screen(co, target, variants)
        if (trial := substitute.construct(co, spec, scale)) is not None
    ]
    return substitute.finish(scan, parents, shape, co, target, broad)
