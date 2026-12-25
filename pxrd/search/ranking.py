"""Score optional beam slots using the current partial combination only."""

import numpy as np
from scipy.ndimage import maximum_filter1d
from scipy.signal import find_peaks
from sklearn.ensemble import ExtraTreesClassifier

from pxrd.search.beam import order, predict

BASE = (
    "depth",
    "loss",
    "missing",
    "overlap",
    "min_coef",
    "max_coef",
    "min_removal",
    "max_removal",
    "peak_overlap",
    "residual_max",
    "overshoot",
    "residual_roughness",
)
WEAK = ("weak_count", "weak_covered", "weak_unique", "weak_fraction", "weak_error")


LOCAL = ("local_mean", "local_fraction", "local_unique", "local_min_single", "local_intensity")


def weak_peaks(y, sigma_factor=3.0):
    """0.02 degree, background-corrected grid. Estimate noise from the quiet half.

    Use the MAD of first differences (uncorrelated-noise equivalent), with an
    additional prominence and width check. A peak is not a phase identification.
    """
    if len(y) < 3 or not np.isfinite(y).all() or y.max() <= 0:
        return np.empty(0, dtype=int), 0.0
    y = np.asarray(y, dtype=float) / y.max()
    quiet = y <= np.median(y)
    diffs = np.diff(y)[quiet[:-1] & quiet[1:]]
    if not len(diffs):
        diffs = np.diff(y)
    sigma = 1.4826 * np.median(abs(diffs - np.median(diffs))) / np.sqrt(2)
    floor = max(sigma_factor * sigma, 1e-8)
    peaks, _ = find_peaks(
        y, height=(np.nextafter(floor, np.inf), 0.1), prominence=floor, width=3, distance=6
    )
    return peaks, float(sigma)


def nearby_maxima(ref, weak):
    """Sample positive local maxima only, keeping offsets from -3 through +3 bins."""
    signal = np.zeros_like(ref)
    maxima, _ = find_peaks(ref)
    signal[maxima] = np.maximum(ref[maxima], 0)
    return np.pad(signal, 3)[weak[:, None] + np.arange(7)]


def local_evidence(observed, windows, weights):
    """Score height agreement and proximity without counting broad peak tails."""
    if not len(observed):
        return [0.0] * len(LOCAL)
    if np.any(observed <= 0) or not len(weights) or np.any(np.asarray(weights) < 0):
        raise ValueError("expected positive weak peaks and nonnegative coefficients")
    ratio = np.asarray(windows) * np.asarray(weights)[:, None, None] / observed[None, :, None]
    if ratio.shape != (len(weights), len(observed), 7) or np.any(ratio < 0):
        raise ValueError("invalid local reference peaks")
    similarity = np.minimum(ratio, 1.0 / np.maximum(1.0, ratio))
    score = (similarity * np.exp(-(np.arange(-3, 4) ** 2) / 8)).max(axis=2)
    best = score.max(axis=0)
    covered = score >= 0.5
    unique = covered.sum(axis=0) == 1
    return [
        best.mean(),
        (best >= 0.5).mean(),
        unique.mean(),
        (covered & unique).sum(axis=1).min(),
        (best @ observed) / observed.sum(),
    ]


def attributes(query, states, refs, *, local=False):
    """No sample ID, DB key, ground-truth count or reference supplied to a model."""
    weak, _ = weak_peaks(query)
    ids = sorted({i for s in states for i in s.rows})
    peaks = {i: maximum_filter1d(refs[i], 7)[weak] for i in ids}
    windows = {i: nearby_maxima(refs[i], weak) for i in ids} if local else {}
    features = []
    for s in states:
        residual = query - predict(s, refs)
        weights = np.asarray(s.coef)
        # Increase in squared loss if one term is removed, other weights fixed.
        change = []
        for i, w in zip(s.rows, weights):
            r = refs[i]
            change.append(2 * w * (r @ residual) + w * w * (r @ r))
        signal = np.stack([refs[i] for i in s.rows])
        strong = signal > 0.1 * signal.max(axis=1, keepdims=True)
        hits = strong.sum(0)
        overlap = (hits > 1).sum() / max(1, (hits > 0).sum())
        counts = np.zeros(len(weak), int)
        for i, w in zip(s.rows, weights):
            counts += w * peaks[i] >= 0.5 * query[weak]
        covered = np.count_nonzero(counts)
        features.append(
            [
                len(s.rows),
                s.loss,
                s.missing,
                s.overlap,
                min(weights),
                max(weights),
                min(change),
                max(change),
                overlap,
                residual.max(),
                -residual.min(),
                np.linalg.norm(np.diff(residual)),
                len(weak),
                covered,
                np.sum(counts == 1),
                covered / max(1, len(weak)),
                np.linalg.norm(residual[weak]),
            ]
        )
        if local:
            features[-1].extend(local_evidence(query[weak], [windows[i] for i in s.rows], weights))
    x = np.asarray(features, dtype="f")
    if not np.isfinite(x).all():
        raise ValueError("non-finite candidate features")
    return x


class Collect:
    """Log training pools, using only deterministic non-learned choices for roll-in."""

    def __init__(self, *, local=False):
        self.local = local
        self.groups = []

    def __call__(self, query, depth, pool, refs):
        self.groups.append(
            (attributes(query, pool, refs, local=self.local), [s.rows for s in pool])
        )
        return pool[:8]

    def labelled(self, correct):
        # Assign binary labels only after the search. One group per scan/depth.
        for x, rows in self.groups:
            yield x, np.asarray([correct(row) for row in rows], dtype=np.int32)


class Policy:
    def __init__(self, groups, method="extra", weak=True, seed=2027, *, local=False):
        if method not in ("extra", "rank"):
            raise ValueError(method)
        if local and not weak:
            raise ValueError("local features extend the complete weak-peak model")
        self.local = local
        self.cols = len(BASE) + (len(WEAK) if weak else 0) + (len(LOCAL) if local else 0)
        if any(matrix.shape[1] < self.cols for matrix, _ in groups):
            raise ValueError("incomplete training attributes")
        self.method = method
        mixed = [(x, y) for x, y in groups if y.min() != y.max()]
        self.mixed = len(mixed)
        if not mixed:
            raise ValueError("no training group with both a positive and a negative")
        train = mixed if method == "rank" else groups
        x = np.concatenate([g[0] for g in train])[:, : self.cols]
        y = np.concatenate([g[1] for g in train])
        if method == "extra":
            self.model = ExtraTreesClassifier(
                n_estimators=96,
                min_samples_leaf=3,
                class_weight="balanced",
                random_state=seed,
                n_jobs=1,
            ).fit(x, y)
        else:
            from lightgbm import LGBMRanker

            self.model = LGBMRanker(
                objective="lambdarank",
                n_estimators=96,
                num_leaves=15,
                random_state=seed,
                deterministic=True,
                force_col_wise=True,
                n_jobs=1,
                verbosity=-1,
            ).fit(x, y, group=[len(g[1]) for g in train])

    def __call__(self, query, depth, pool, refs):
        if len(pool) <= 8:
            return pool
        x = attributes(query, pool, refs, local=self.local)[:, : self.cols]
        if self.method == "extra":
            score = self.model.predict_proba(x)[:, 1]
        else:
            score = self.model.booster_.predict(x, num_threads=1)
        if not np.isfinite(score).all():
            raise ValueError("non-finite model scores")
        return [pool[i] for i in np.argsort(-score, kind="stable")[:8]]


def merge(first, second, limit=40):
    """Merge two already shortlisted runs, then apply a shared cap per depth."""
    merged = []
    for i in range(max(len(first), len(second))):
        unique = {}
        for run in (first, second):
            if i < len(run):
                for state in run[i]:
                    unique.setdefault(state.rows, state)
        merged.append(sorted(unique.values(), key=order)[:limit])
    return merged
