"""After all grading, recheck chemistry separation on pinned public row lists.

No individual formula, row number, sample, partition or per-sample outcome
is exported. The diagnostic does not return a new submission or score.
"""

import argparse
import hashlib
import itertools
import json
import math
from collections import Counter
from contextlib import closing
from pathlib import Path

import numpy as np

from pxrd.expand import layer
from pxrd.refit import dependence, extra_draw, holdout_draw, novelty, weak_pairs
from pxrd.refit.lineup import digest
from pxrd.search import feature_draw, manifest

LATER = {
    "novelty": (weak_pairs.PRIOR, 1500),
    "weakpairs": (feature_draw.PREVIOUS, 360),
    "ranking": (feature_draw.TRAIN, 4200),
    "feature-trial": (extra_draw.PREVIOUS, 4200),
    "extra-trial": ("7c2e56e464670893d134846f2fc79c170a5caf20aa8ca221b5d24f590dd3516e", 1400),
    "holdout": ("f0e0795a9f5e61d3a51bc1ac1ed83091b4cb322b800e9801bc12645a1fb091cb", 2400),
    "oblique": ("b322c19637c6a51bd5dd2a0030e37cd402462de05412d6f5c49e154465eb720b", 1200),
    "counting": ("7dc0fbe4699d13150e75d9d30a44cd38a7a528cc1593102ffe4a87d72539cde3", 1200),
    "regimes": ("864f9ff44e380ff8504f88aed8ce5812d1f248a8f616c146dfc2215f4494e1fb", 1200),
}
PANELS = ("holdout", "oblique", "counting", "regimes")
TRAINING = ("precision/split/train.json", "precision/faint/train.json", "ranking")


def normalized(raw):
    """Compute reduced multiplicities directly from the ordered atomic numbers."""
    numbers = np.frombuffer(raw, "<i4")
    if not len(numbers) or numbers.min() < 1 or numbers.max() > 118:
        raise ValueError("invalid atomic numbers")
    counts = np.bincount(numbers)
    factor = math.gcd(*map(int, counts))
    return np.repeat(np.arange(len(counts), dtype=np.uint8), counts // factor).tobytes()


def indices(content, *, ranking=False):
    start = 1 if ranking else 0
    rows = set()
    for case in json.loads(content):
        if not case:
            raise ValueError("empty list of phases")
        for i in case:
            if type(i) is not int or not start <= i < holdout_draw.X_SIZE + start:
                raise ValueError("bad public record")
            rows.add(i - start)
    return rows


def lists():
    checksum = hashlib.sha256()
    records = {}
    for name in novelty.MANIFESTS:
        raw = Path(name).read_bytes()
        checksum.update((hashlib.sha256(raw).hexdigest() + "  " + name + "\n").encode())
        records[name] = indices(raw)
    if checksum.hexdigest() != novelty.PREVIOUS:
        raise ValueError("changed earlier list")
    records["earlier"] = set().union(*records.values())
    if len(records["earlier"]) != 44700:
        raise ValueError("unexpected earlier row count")
    for label, (pin, size) in LATER.items():
        path = Path("rank_train.json") if label == "ranking" else Path(label, "cases.json")
        raw = path.read_bytes()
        if hashlib.sha256(raw).hexdigest() != pin:
            raise ValueError("changed public source list")
        records[label] = indices(raw, ranking=label == "ranking")
        if len(records[label]) != size:
            raise ValueError("wrong unique row count")
    return records


def type_comparisons(types):
    output = {}
    for left, right in itertools.combinations(types, 2):
        before = set(types[left])
        after = types[right]
        output[left + " / " + right] = dict(
            shared_types=len(before & set(after)),
            right_rows=sum(group in before for group in after),
        )
    return output


def census(records, db):
    formulas, types = {}, {}
    for row in sorted(set().union(*records.values())):
        key, raw = db.execute(
            "SELECT formula,numbers FROM systems WHERE id=?", (row + 1,)
        ).fetchone()
        if normalized(raw) != key:
            raise ValueError("database formula differs from atomic counts")
        formulas[row] = key
    source = {k: {formulas[i] for i in rows} for k, rows in records.items()}
    counts = {}
    used = set()
    for label in ("earlier", *LATER):
        group = source[label]
        overlap = len(group & used)
        if label != "ranking" and (
            overlap or (label != "earlier" and len(group) != len(records[label]))
        ):
            raise ValueError("unexpected repeated formula")
        counts[label] = dict(
            rows=len(records[label]),
            distinct=len(group),
            overlap=overlap,
            added=len(group) - overlap,
            cumulative=len(used | group),
        )
        used.update(group)
    for name, n in (
        ("earlier", 39709),
        ("ranking", 45212),
        ("extra-trial", 50812),
        ("counting", 55612),
        ("regimes", 56812),
    ):
        if counts[name]["cumulative"] != n:
            raise ValueError("unexpected formula census")
    for name in ("ranking", *PANELS):
        types[name] = []
        reserved = range(5) if name == "ranking" else (6,)
        for row in sorted(records[name]):
            record = db.execute(
                "SELECT numbers,positions,cell FROM systems WHERE id=?", (row + 1,)
            ).fetchone()
            kind = manifest.prototype(record)
            if kind is None or manifest.partition(kind) not in reserved:
                raise ValueError("unknown or incorrectly partitioned anonymous type")
            types[name].append(kind)
        counts[name]["types"] = len(set(types[name]))
    exposed = {name: source[name] for name in TRAINING}
    exposed["training"] = set().union(*exposed.values())
    exposed.update({name: source[name] for name in ("earlier", *LATER)})
    exposed["all"] = used
    return counts, type_comparisons(types), exposed


def membership(rows, sources, columns):
    """Summarize held-out correctness by phase count. Return counts only."""
    phases = Counter(itertools.chain.from_iterable(rows))
    if not phases or not columns or any(len(column) != len(rows) for column in columns.values()):
        raise ValueError("incomplete official results")
    overlap, details = {}, {}
    for label, pool in sources.items():
        shared = pool & phases.keys()
        mask = [any(f in shared for f in row) for row in rows]
        overlap[label] = dict(
            distinct=len(pool),
            shared=len(shared),
            phases=sum(phases[k] for k in shared),
            observations=sum(mask),
        )
        if label not in ("training", "all"):
            continue
        slices = {}
        for status in (False, True):
            subset = [i for i, b in enumerate(mask) if b == status]
            cells = {}
            for k in range(5):
                keep = [i for i in subset if not k or len(rows[i]) == k]
                cells[str(k) if k else "all"] = dict(
                    n=len(keep),
                    **{name: sum(int(column[i]) for i in keep) for name, column in columns.items()},
                )
            slices["shared" if status else "other"] = cells
        details[label] = slices
    return dict(distinct_development=len(phases), overlap=overlap, subsets=details)


def completed(folder, pin):
    path = folder / "score.json"
    frozen = folder / "frozen.json"
    if digest(path) != pin or json.loads(path.read_bytes())["frozen"] != digest(frozen):
        raise ValueError("changed synthetic scores or forecasts")
    if json.loads(frozen.read_bytes())["draw"] != digest(folder / "draw.sha256"):
        raise ValueError("unregistered synthetic draw")


def analyze(dev, registry, ledger, scores):
    for label, pin in zip(PANELS, scores, strict=True):
        completed(Path(label), pin)
    if digest(registry) != ledger or len(registry.read_text().splitlines()) <= 114:
        raise ValueError("expected completed official comparisons")
    holdout_draw.check_catalogue(Path("xdb"), weak_pairs.X)
    with closing(layer.open_bank(Path("xdb"))) as db:
        counts, sharing, sources = census(lists(), db)
    rows, columns = dependence.official_data(dev, registry, ledger)
    leader = max(columns, key=lambda name: int(columns[name].sum()))
    kept = {key: columns[key] for key in ("A", "D40", "W80", dependence.BANDS, leader)}
    return dict(
        ledger=ledger,
        frozen_scores=dict(zip(PANELS, scores, strict=True)),
        sources=counts,
        types=sharing,
        leader=leader,
        **membership(rows, sources, kept),
    )


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dev", type=Path)
    parser.add_argument("registry", type=Path)
    parser.add_argument("ledger")
    parser.add_argument("scores", nargs=4, metavar="PANEL_SHA")
    args = parser.parse_args()
    print(json.dumps(analyze(**vars(args)), indent=2, allow_nan=False))
