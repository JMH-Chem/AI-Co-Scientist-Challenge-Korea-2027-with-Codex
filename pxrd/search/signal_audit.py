"""Input quality summary and optional post-hoc phase-count diagnostic for validation."""

import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
from sklearn.metrics import roc_auc_score

from pxrd.common import read_inputs
from pxrd.search.ranking import weak_peaks


def describe(counts):
    return dict(
        n=len(counts),
        n_zero=int(np.sum(counts == 0)),
        q10_median_q90=np.percentile(counts, [10, 50, 90]).tolist(),
        total=int(sum(counts)),
    )


def audit_inputs(root, validation=False):
    checks = {}
    manifest = root / "SHA256SUMS-val"
    expected = {
        name: h
        for h, name in (s.split(maxsplit=1) for s in manifest.read_text().splitlines() if s.strip())
    }
    for file in ("inputs/profiles.npz", "inputs/samples.json"):
        checks[file] = hashlib.sha256((root / file).read_bytes()).hexdigest()
        if checks[file] != expected.get(file):
            raise ValueError("input checksum mismatch")
    ids, _, profiles = read_inputs(root / "inputs")
    measurements = {
        factor: np.asarray([len(weak_peaks(y, factor)[0]) for y in profiles])
        for factor in (3, 5, 7)
    }
    stats = {factor: describe(counts) for factor, counts in measurements.items()}
    if validation:
        # Load only counts after freezing measurements. Do not export IDs or per-row data.
        key = "reference/target.json"
        buf = (root / key).read_bytes()
        checks[key] = hashlib.sha256(buf).hexdigest()
        if checks[key] != expected.get(key):
            raise ValueError("wrong validation references")
        target = json.loads(buf)
        if set(target) != set(ids):
            raise ValueError("inconsistent IDs")
        true_k = np.asarray([len(target[sid]) for sid in ids])
        if np.bincount(true_k).tolist() != [0, 1000, 334, 333, 333]:
            raise ValueError("expected the 2,000 development observations")
        for factor, values in measurements.items():
            stats[factor]["phases"] = {k: describe(values[true_k == k]) for k in range(1, 5)}
            stats[factor]["auc_34_vs_12"] = float(roc_auc_score(true_k >= 3, values))
    return dict(samples=len(ids), checksums=checks, peaks=stats)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path, help="path to the validation pxrd-challenge root")
    parser.add_argument(
        "--validation", action="store_true", help="include post-hoc group summaries"
    )
    print(json.dumps(audit_inputs(**vars(parser.parse_args())), indent=2))
