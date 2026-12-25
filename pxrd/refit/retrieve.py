"""Search over all counts. The only inputs are the measurement and its elements."""

from dataclasses import dataclass

import numpy as np
import pxrd_response
from scipy.ndimage import gaussian_filter1d

from pxrd.expand import segments
from pxrd.refit.fit import Background, normalized
from pxrd.refit.profile import SHAPES, adjoint
from pxrd.search.beam import State, diversify, fit, leaders, predict, project_blocks


@dataclass
class Catalogue:
    bank: object
    ids: np.ndarray
    sets: object
    elements: frozenset

    def __post_init__(self):
        if not len(self.ids):
            raise ValueError("empty element-filtered catalogue")
        self.spans = self.bank.spans[self.ids]
        self.complete = np.flatnonzero(self.sets.equal(self.elements))
        self.symbols = {}

    def learn(self, rows):
        for r, i in zip(rows, np.searchsorted(self.ids, rows)):
            if i == len(self.ids) or self.ids[i] != r:
                raise ValueError("ineligible row")
            self.symbols[r] = self.sets[i]

    def project(self, profiles):
        return segments.apply(project_blocks, self.bank.data, self.spans, profiles.T).T.copy()

    def norm(self, weight):
        est = segments.apply(
            pxrd_response.reliability, self.bank.data, self.spans, np.ascontiguousarray(weight, "f")
        )
        return np.maximum(est, 0.01)


def screened(energy, n, include, nc):
    ids = leaders(energy, n)
    if len(include):
        ids = np.union1d(ids, include[leaders(energy[include], nc)])
    return ids


def estimate(scan, catalogue):
    """Choose a profile from a bank of line shapes, then refine it continuously."""
    w = 1.0 / (scan.env[::2] + 0.026)
    bg = Background(w)
    probes = np.stack([adjoint(bg.project(scan.low) * bg.root, sh)[0] for sh in SHAPES])
    norm = catalogue.norm(gaussian_filter1d(w, 3.2))
    scores = catalogue.project(probes) / norm
    values = {}
    seeds = set()
    for shape, raw in zip(SHAPES, scores):
        ix = screened(raw, 15, catalogue.complete, 5)
        ids = catalogue.ids[ix].tolist()
        seeds.update(ids)
        x = normalized(bg.project(scan.design(ids, shape, 0.02)))
        c = x @ bg.project(scan.low)
        j = int(c.argmax())
        best = values.get(shape.split)
        if best is None or c[j] > best[0]:
            values[shape.split] = float(c[j]), shape, (ids[j],)
    shapes = []
    for score, shape, rows in values.values():
        refined = scan.refine(rows, shape, broad=True)
        shapes.append((scan.linear(rows, refined), refined))
    shapes.sort(reverse=True)
    return shapes[0][1], shapes[1][1], sorted(seeds)


class Search:
    def __init__(self, scan, catalogue, shape, weighted=True):
        self.scan = scan
        self.cat = catalogue
        self.shape = shape
        self.refs = {}
        width = shape.width / 2.355
        smooth = gaussian_filter1d(scan.low, max(width / 0.03, 1.0))
        # Winsorize the weights. Count noise dominates very low intensities.
        floor = max(0.0075, 2.5 / scan.counts)
        w = 1.0 / (smooth + floor) if weighted else np.ones_like(smooth)
        self.bg = Background(w)
        self.query = normalized(self.bg.project(scan.low)).astype("f")
        self.norm = self.cat.norm(gaussian_filter1d(w, max(width / 0.02, 1.0)))

    def project(self, residual):
        probes = adjoint(np.asarray(residual) * self.bg.root, self.shape)
        return self.cat.project(probes) / self.norm

    def load(self, rows):
        if missing := sorted(set(rows).difference(self.refs)):
            self.cat.learn(missing)
            for start in range(0, len(missing), 80):
                batch = missing[start : start + 80]
                x = self.scan.design(batch, self.shape, 0.02)
                data = normalized(self.bg.project(x)).astype("f")
                self.refs.update(zip(batch, data))

    def refit(self, proposals):
        self.load([r for rows in proposals for r in rows])
        return fit(proposals, None, self.query, self.refs, self.cat.symbols, self.cat.elements)

    def propose(self, parents, residual, closure=12, free=14):
        proposals = set()
        cat = self.cat
        projection = self.project(residual)
        for rows, raw in zip(parents, projection):
            missing = cat.elements.difference(*(cat.symbols[r] for r in rows))
            if rows:
                raw[np.searchsorted(cat.ids, rows)] = -np.inf
            if missing:
                howmany = cat.sets.coverage(missing)
                complete = np.flatnonzero(howmany == len(missing))
                ids = screened(raw, free if rows else 48, complete, closure if rows else 40)
                # Partial closures can be better parents than today's best complete fit.
                best = max(0.0, raw.max())
                more = leaders(raw + (0.14 * best) * howmany, 8 if rows else 16)
                ids = np.union1d(ids, more)
            else:
                ids = leaders(raw, free)
            for j in ids:
                if np.isfinite(raw[j]):
                    proposals.add(tuple(sorted((*rows, int(cat.ids[j])))))
        return proposals

    @staticmethod
    def rank(state):
        return (state.missing > 0, state.loss + state.missing * 0.12, state.rows)

    def advance(self, states, width):
        # Keep residual diversity. A second queue is independent of elemental
        # completion so that weak spurious closures cannot evict every parent.
        a = sorted(states, key=lambda s: (s.loss + 0.008 * s.missing, s.rows))
        b = sorted(states, key=lambda s: (s.loss, s.rows))
        main = diversify(a, self.refs, width)
        chosen = {s.rows: (s, v) for s, v in main[: 3 * width // 4]}
        for s, v in diversify(b, self.refs, width) + main:
            chosen.setdefault(s.rows, (s, v))
            if len(chosen) == width:
                break
        return list(chosen), np.stack([self.query - v for _, v in chosen.values()])

    def beam(self, seeds, width=16, limit=80):
        parents = [()]
        residual = self.query[None, :]
        levels = []
        for k in range(1, 5):
            proposals = self.propose(parents, residual)
            if k == 1:
                proposals.update((r,) for r in seeds)
            states = self.refit(proposals)
            if not states:
                break
            levels.append(sorted(states, key=self.rank)[:limit])
            if k < 4:
                parents, residual = self.advance(states, width)
        return levels

    def swap(self, levels, rounds=1, limit=80):
        """Release one phase at a time and search the entire bank for replacements."""
        levels = [list(layer) for layer in levels]
        seen = set()
        for _ in range(rounds):
            changed = False
            for depth in range(1, len(levels)):
                layer = levels[depth]
                parents = set()
                for s in layer[:6]:
                    for j in range(depth + 1):
                        p = s.rows[:j] + s.rows[j + 1 :]
                        if p not in seen:
                            parents.add(p)
                if not parents:
                    continue
                seen.update(parents)
                fitted = self.refit(parents)
                if not fitted:
                    continue
                proposals = self.propose(
                    [s.rows for s in fitted],
                    np.stack([self.query - predict(s, self.refs) for s in fitted]),
                    closure=20,
                    free=12,
                )
                prior = {s.rows for s in layer}
                proposals -= prior
                if not proposals:
                    continue
                new = sorted([*layer, *self.refit(proposals)], key=self.rank)[:limit]
                if new[0].rows != layer[0].rows:
                    changed = True
                levels[depth] = new
            if not changed:
                break
        return levels


def combine(levels):
    """Ordered deduplication across independent searches."""
    return [
        sorted({s.rows for a in levels if len(a) > k for s in a[k]})
        for k in range(max(map(len, levels), default=0))
    ]


def state_for(rows, symbols, elements, loss=0.0):
    used = frozenset.union(*(symbols[r] for r in rows))
    return State(
        rows, (), loss, len(elements - used), sum(len(symbols[r]) for r in rows) - len(used)
    )
