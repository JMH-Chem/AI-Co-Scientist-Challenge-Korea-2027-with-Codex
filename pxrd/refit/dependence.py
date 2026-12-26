"""Aggregate-only diagnostic AFTER official scoring. No inputs to inference."""

import argparse
import hashlib
import json
import subprocess
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np

from pxrd.expand.merge import reduced
from pxrd.refit import report
from pxrd.refit.partial import load
from pxrd.refit.retry_grade import OFFICIAL, file_hash
from pxrd.refit.score_stability import COHORTS, INDEX

DRAWS = 10000
SEED = 20780314
BANDS = "J · BANDS"
PAIRS = (
    ("J · ENSEMBLE", BANDS),
    ("B40", "A"),
    ("D40", "B40"),
    ("D40", "D0"),
    ("W80", "U80"),
    (BANDS, "A"),
    (BANDS, "J · VARIANTS"),
    ("J · BRANCHES", BANDS),
)


def components(rows):
    """Connect on any shared reduced formula, including transitive paths."""
    parent = list(range(len(rows)))
    first, repeated = {}, set()

    def find(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    for i, row in enumerate(rows):
        if not 1 <= len(row) <= 4 or not all(row):
            raise ValueError("expected one to four nonempty composition keys")
        for key in set(row):
            other = first.setdefault(key, i)
            if other != i:
                repeated.add(key)
                a, b = find(i), find(other)
                parent[max(a, b)] = min(a, b)
    groups = defaultdict(list)
    for i in range(len(rows)):
        groups[find(i)].append(i)
    if not groups:
        raise ValueError("empty collection")
    return list(groups.values()), len(first), len(repeated)


def across_components(groups, delta):
    """First column counts observations, remaining columns give net gains."""
    if (
        delta.ndim != 2
        or not np.issubdtype(delta.dtype, np.signedinteger)
        or min(delta.shape) < 1
        or (delta < -1).any()
        or (delta > 1).any()
        or any(not g for g in groups)
        or sorted(i for g in groups for i in g) != list(range(len(delta)))
    ):
        raise ValueError("expected a partition and paired verdict differences")
    return np.array([[len(g), *delta[g].sum(axis=0)] for g in groups], dtype=np.int64)


def bootstrap(blocks, draws=DRAWS):
    """Sample whole blocks. Denominators generally differ between draws."""
    if (
        blocks.ndim != 2
        or not np.issubdtype(blocks.dtype, np.signedinteger)
        or len(blocks) < 1
        or blocks.shape[1] < 2
        or (blocks[:, 0] < 1).any()
        or (np.abs(blocks[:, 1:]) > blocks[:, :1]).any()
        or draws < 1
    ):
        raise ValueError("invalid component totals")
    if len(blocks) == 1:
        return [None] * (blocks.shape[1] - 1)
    patterns, counts = np.unique(blocks, axis=0, return_counts=True)
    rng = np.random.Generator(np.random.PCG64(SEED))
    frequency = rng.multinomial(len(blocks), counts / len(blocks), size=draws)
    totals = frequency @ patterns
    pp = 100 * totals[:, 1:] / totals[:, :1]
    return np.quantile(pp, [0.025, 0.5, 0.975], axis=0, method="inverted_cdf").T.tolist()


def summary(delta, sizes, net):
    n = len(delta)
    left = None
    if len(sizes) > 1:
        removed = 100 * (int(delta.sum()) - net) / (n - sizes)
        left = [float(removed.min()), float(removed.max())]
    return dict(
        gain=int((delta > 0).sum()),
        loss=int((delta < 0).sum()),
        positive=int((net > 0).sum()),
        negative=int((net < 0).sum()),
        tied=int((net == 0).sum()),
        per_observation_pp=float(100 * delta.mean()),
        per_component_pp=float(100 * (net / sizes).mean()),
        excluding_one_pp=left,
    )


def comparisons(tallies):
    if BANDS not in tallies:
        raise ValueError("BANDS comparison is missing")
    kept, skipped = [], []
    for pair in PAIRS:
        (kept if all(name in tallies for name in pair) else skipped).append(pair)
    leader = max(tallies, key=tallies.get)
    extra = None
    if leader not in {name for pair in kept for name in pair}:
        extra = (leader, BANDS)
        kept.append(extra)
    return kept, skipped, extra


def aggregate(rows, columns, draws=DRAWS):
    groups, unique, repeated = components(rows)
    phases = np.array([len(r) for r in rows])
    singleton = np.zeros(len(rows), bool)
    for group in groups:
        if len(group) == 1:
            singleton[group[0]] = True
    if any(c.shape != phases.shape or c.dtype != bool for c in columns.values()):
        raise ValueError("expected one boolean per observation and method")
    kept, skipped, extra = comparisons({k: int(v.sum()) for k, v in columns.items()})
    if not kept:
        raise ValueError("no registered comparison")
    methods = {m for pair in kept for m in pair}
    delta = np.column_stack([columns[a].astype(np.int64) - columns[b] for a, b in kept])
    totals = across_components(groups, delta)
    clusters = bootstrap(totals, draws)
    individuals = bootstrap(np.column_stack((np.ones(len(rows), np.int64), delta)), draws)
    comparisons_out = []
    for i, pair in enumerate(kept):
        comparisons_out.append(
            dict(
                pair=pair,
                post_hoc=pair == extra,
                component_bootstrap_pp=clusters[i],
                sample_bootstrap_pp=individuals[i],
                **summary(delta[:, i], totals[:, 0], totals[:, i + 1]),
            )
        )

    def table(mask):
        return dict(
            n=int(mask.sum()),
            phases=np.bincount(phases[mask], minlength=5)[1:].tolist(),
            hits={k: int(columns[k][mask].sum()) for k in sorted(methods)},
        )

    return dict(
        n=len(rows),
        phases=int(phases.sum()),
        unique=unique,
        repeated=repeated,
        components=len(groups),
        sizes=Counter(map(len, groups)),
        largest=max(map(len, groups)),
        singleton=table(singleton),
        linked=table(~singleton),
        comparisons=comparisons_out,
        skipped=skipped,
        draws=draws,
        seed=SEED,
    )


def official_data(dev, manifest, pin):
    """Confirm official files and frozen score registry before opening any CIF."""
    if file_hash(manifest) != pin or file_hash(dev / "SHA256SUMS-val") != OFFICIAL:
        raise ValueError("unregistered development package or score list")
    previous = COHORTS["bands"]
    prefix = b"".join(manifest.read_bytes().splitlines(keepends=True)[: previous.size])
    if hashlib.sha256(prefix).hexdigest() != previous.digest:
        raise ValueError("earlier official comparison changed")
    entries = report.registry(manifest)
    root = (dev / "reference").resolve(strict=True)
    if file_hash(root / "target.json") != INDEX:
        raise ValueError("different reference index")
    subprocess.run(["sha256sum", "--quiet", "--check", "SHA256SUMS-val"], cwd=dev, check=True)
    index = report.read(root / "target.json")
    ids = sorted(index)
    counts = np.array([len(index[sid]) for sid in ids])
    if tuple(np.bincount(counts, minlength=5)) != (0, *report.GROUPS):
        raise ValueError("wrong phase counts")
    columns = {}
    for name, path in entries:
        data = report.read(path)
        by_size, correct = report.score(data)
        if data["samples"].keys() != index.keys():
            raise ValueError("different set of cases")
        verdicts = np.array([sid in correct for sid in ids])
        if [int(verdicts[counts == k].sum()) for k in range(1, 5)] != by_size:
            raise ValueError("phase totals disagree with index")
        columns[name] = verdicts

    def key(path):
        crystal = load(root, path)
        if not crystal.is_ordered or not len(crystal):
            raise ValueError("expected a nonempty ordered structure")
        return reduced(tuple(crystal.atomic_numbers))

    rows = [tuple(key(p) for p in index[sid]) for sid in ids]
    return rows, columns


def analyze(dev, manifest, pin):
    rows, columns = official_data(dev, manifest, pin)
    return dict(ledger=pin, methods=len(columns), **aggregate(rows, columns))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("development", type=Path)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("pin")
    args = parser.parse_args()
    print(
        json.dumps(
            analyze(args.development, args.manifest, args.pin),
            ensure_ascii=False,
            indent=2,
            sort_keys=True,
        )
    )
