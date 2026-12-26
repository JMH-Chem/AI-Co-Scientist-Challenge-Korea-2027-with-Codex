"""Post-score descriptive checks on a fixed cohort, never used for inference.

Keep a row intact when resampling so that methods are evaluated on the same
draw. No prediction, example identifier or individual verdict is exported.
"""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path
from typing import NamedTuple

import numpy as np

from pxrd.refit import report

MANIFEST = "428711d66947da6ace12ac944628b1b3c39df46af4ade1b7b4a9221d873905e0"
INDEX = "152cab50730316475e6f7465ac6e643ac8db231824d9ff365450fc1ac3116dff"
FIRST = ["A", "B40", "B80", "D40", "D80", "U80", "W80"]
PRIMARY = "J · VARIANTS"
SEED = 20710704
DRAWS = 10000


class Cohort(NamedTuple):
    digest: str
    size: int
    primary: str
    hits: int
    distinct: int


COHORTS = {
    "variants": Cohort(MANIFEST, 107, PRIMARY, 1765, 84),
    "bands": Cohort(
        "05f40db074bd16d5f5d7e72e1877d34550e0f6933960172a71910324c125eb8f",
        111,
        "J · BANDS",
        1769,
        88,
    ),
}


def load(manifest, index, cohort="variants"):
    spec = COHORTS[cohort]
    for path, pin in ((manifest, spec.digest), (index, INDEX)):
        if hashlib.sha256(path.read_bytes()).hexdigest() != pin:
            raise ValueError(f"expected the frozen {spec.size}-run cohort and original phase index")
    entries = report.registry(manifest)
    labels = [name for name, _ in entries]
    if len(entries) != spec.size or labels[:7] != FIRST or labels.count(spec.primary) != 1:
        raise ValueError("unexpected result names")
    index = report.read(index)
    if len(index) != report.TOTAL or not all(
        isinstance(group, list) and 1 <= len(group) <= 4 for group in index.values()
    ):
        raise ValueError("invalid index")
    ids = sorted(index)
    sizes = np.asarray([len(index[sid]) for sid in ids])
    cells = [sizes == k for k in range(1, 5)]
    if tuple(mask.sum() for mask in cells) != report.GROUPS:
        raise ValueError("incorrect strata")
    columns = []
    for _, file in entries:
        data = report.read(file)
        totals, hits = report.score(data)
        if index.keys() != data["samples"].keys():
            raise ValueError("different sets of samples")
        verdicts = np.array([sid in hits for sid in ids])
        if [int(verdicts[mask].sum()) for mask in cells] != totals:
            raise ValueError("stratum counts disagree")
        columns.append(verdicts)
    matrix = np.column_stack(columns)
    j = labels.index(spec.primary)
    if matrix[:, j].sum() != spec.hits or matrix.sum(axis=0).max() != spec.hits:
        raise ValueError("unexpected leader")
    return [matrix[mask] for mask in cells], j


def coverage(x, j, first):
    if x.ndim != 2 or x.dtype != bool or not 0 < first <= j < x.shape[1]:
        raise ValueError("expected early and late methods")
    other = np.delete(x, j, axis=1)
    early = other[:, :first].any(axis=1)
    late = other[:, first:].any(axis=1)
    chosen = x[:, j]
    return Counter(
        n=len(x),
        correct=int(chosen.sum()),
        all_correct=int(x.all(axis=1).sum()),
        only_primary=int((chosen & ~early & ~late).sum()),
        early=int((~chosen & early & ~late).sum()),
        late=int((~chosen & ~early & late).sum()),
        both=int((~chosen & early & late).sum()),
        none=int((~chosen & ~early & ~late).sum()),
    )


def distinct(groups, j):
    """Collapse identical columns over the ENTIRE cohort in registry order."""
    x = np.vstack(groups)
    if not 0 <= j < x.shape[1] or x.dtype != bool:
        raise ValueError("bad primary column")
    keys = {}
    for i, column in enumerate(x.T):
        keys.setdefault(column.tobytes(), i)
    indices = list(keys.values())
    return indices, indices.index(keys[x[:, j].tobytes()])


def resample(groups, primary, draws=DRAWS, seed=SEED):
    keep, leader = distinct(groups, primary)
    if draws < 1 or len(keep) < 2 or any(len(x) == 0 for x in groups):
        raise ValueError("expected nonempty strata and distinct outcomes")
    rng = np.random.Generator(np.random.PCG64(seed))
    totals = np.zeros((draws, len(keep)), dtype=np.int32)
    for x in groups:
        # Include each sampled observation jointly in every candidate tally.
        patterns, counts = np.unique(x[:, keep], axis=0, return_counts=True)
        weights = rng.multinomial(len(x), counts / len(x), size=draws)
        totals += weights.astype(np.int32) @ patterns.astype(np.int32)
    gap = totals[:, leader] - np.delete(totals, leader, axis=1).max(axis=1)
    bounds = np.quantile(gap, [0.025, 0.50, 0.975], method="inverted_cdf")
    return dict(
        unique=len(keep),
        draws=draws,
        seed=seed,
        first=int((gap > 0).sum()),
        tied=int((gap == 0).sum()),
        behind=int((gap < 0).sum()),
        gap=list(map(int, bounds)),
    )


def summarize(manifest, index, cohort="variants"):
    groups, primary = load(manifest, index, cohort)
    rows = [coverage(x, primary, len(FIRST)) for x in groups]
    joint = resample(groups, primary)
    if joint["unique"] != COHORTS[cohort].distinct:
        raise ValueError("unexpected duplication of sample outcomes")
    return dict(
        by_phase_count=rows,
        total={key: sum(row[key] for row in rows) for key in rows[0]},
        paired=joint,
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("manifest", type=Path)
    parser.add_argument("index", type=Path)
    parser.add_argument("--cohort", choices=COHORTS, default="variants")
    args = parser.parse_args()
    print(json.dumps(summarize(args.manifest, args.index, args.cohort), sort_keys=True, indent=2))
