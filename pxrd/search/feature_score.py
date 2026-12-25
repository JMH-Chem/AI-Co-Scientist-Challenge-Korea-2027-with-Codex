"""Post-freeze comparison of retained mixtures and conditional reranking.

Only synthetic data from the original bank are accepted. Select the depth
from the target only after all ten blind forecasts have been verified.
"""

import argparse
import gzip
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from pxrd.coverage import distinct_match
from pxrd.expand import audit
from pxrd.refit.lineup import digest
from pxrd.search import feature_draw as draw
from pxrd.search.feature_predict import ARCHIVE, ARMS, DEPTHS

PRIMARY = ("D40", "D0")
PAIRS = (
    PRIMARY,
    ("C40", "C0"),
    ("C40", "B40"),
    ("D40", "B40"),
    ("B80", "B40"),
    ("D80", "D40"),
    ("LOCAL40", "D40"),
    ("W80", "U80"),
)
SEED = 20731217


def check_levels(values):
    if tuple(values) != ARMS:
        raise ValueError("missing or reordered policy")
    for name, levels in values.items():
        limit = 80 if name.endswith("80") else 40
        for k, (rows, first) in zip(DEPTHS, levels, strict=True):
            if len(rows) > limit or len(set(map(tuple, rows))) != len(rows):
                raise ValueError("invalid or redundant shortlist")
            for row in rows:
                if (
                    len(row) != k
                    or len(set(row)) != k
                    or row != sorted(row)
                    or any(type(i) is not int or not 0 <= i < draw.BASE for i in row)
                ):
                    raise ValueError("invalid public candidate")
            if (not rows and first is not None) or (
                rows and (first not in rows or any(type(i) is not int for i in first))
            ):
                raise ValueError("winner outside the shortlist")
    for prefix in ("B", "D"):
        for short, long in zip(values[prefix + "40"], values[prefix + "80"], strict=True):
            if short[0] != long[0][:40]:
                raise ValueError("inconsistent shortlist prefix")


def sealed(path, pin, expected):
    if digest(path) != pin:
        raise ValueError("unregistered predictions")
    size = 0
    with gzip.open(path, "rt") as data:
        for index, line in enumerate(data):
            sid, records = json.loads(line)
            if index >= expected or sid != f"features-{index:04}":
                raise ValueError("inconsistent observations")
            check_levels(records)
            size += 1
            yield records
    if size != expected:
        raise ValueError("incomplete frozen predictions")


def matches(target):
    """Screen only formulas before checking exact CIF compatibility.

    Each test component has its own reduced formula. Distinct public rows
    with the same formula can still refer to inequivalent crystals.
    """
    usable = {}
    for ref in target:
        formula = audit.db.execute("select formula from systems where id=?", (ref + 1,)).fetchone()[
            0
        ]
        for (key,) in audit.db.execute("select id from systems where formula=?", (formula,)):
            if key - 1 in usable:
                raise ValueError("repeated target composition")
            usable[key - 1] = ref

    @lru_cache(maxsize=None)
    def accepted(i):
        ref = usable[i]
        return audit.matcher.fit(audit.parse(ref + 1), audit.parse(i + 1))

    @lru_cache(maxsize=None)
    def test(row):
        if len(row) != len(target) or any(i not in usable for i in row):
            return False
        if len({usable[i] for i in row}) != len(target):
            return False
        return distinct_match(
            [[i for i in row if usable[i] == ref and accepted(i)] for ref in target]
        )

    return test


def metrics(depth, levels, hit):
    result = {}
    for name, bank in levels.items():
        rows, first = bank[DEPTHS.index(depth)]
        ok = first is not None and hit(tuple(first))
        retained = any(hit(tuple(row)) for row in rows)
        if ok and not retained:
            raise ValueError("first-place match missing from shortlist")
        result[name] = dict(retained=int(retained), top=int(ok), empty=int(not rows))
    return result


def pairs(results, what):
    values = {}
    for left, right in PAIRS:
        d = [r[left][what] - r[right][what] for r in results]
        gain, loss = d.count(1), d.count(-1)
        values[left + "-" + right] = dict(gain=gain, loss=loss)
    return values


def summarize(results):
    rows = {}
    for i in ("all", 3, 4, "weak", "other"):
        subset = [v for k, weak, v in results if i in ("all", k, ("weak" if weak else "other"))]
        rows[str(i)] = dict(
            n=len(subset),
            totals={
                name: {
                    key: sum(v[name][key] for v in subset) for key in ("retained", "top", "empty")
                }
                for name in ARMS
            },
            retained=pairs(subset, "retained"),
            top=pairs(subset, "top"),
        )
    return rows


def primary(rows):
    key = "-".join(PRIMARY)
    rng = np.random.default_rng(SEED)
    bootstrap = np.zeros(10000, dtype=int)
    n = gain = loss = 0
    for count in DEPTHS:
        record = rows[str(count)]
        pair = record["retained"][key]
        a, b, m = pair["gain"], pair["loss"], record["n"]
        if min(a, b, m - a - b) < 0 or not m:
            raise ValueError("invalid paired counts")
        # Resampling one signed outcome per mixture is equivalent to a
        # multinomial sample of losses, unchanged decisions and gains.
        draws = rng.multinomial(m, np.array([b, m - a - b, a]) / m, size=len(bootstrap))
        bootstrap += draws[:, 2] - draws[:, 0]
        gain += a
        loss += b
        n += m
    if n != rows["all"]["n"] or dict(gain=gain, loss=loss) != rows["all"]["retained"][key]:
        raise ValueError("phase strata disagree with the pooled trial")
    return dict(
        pair=key,
        n=n,
        gain=gain,
        loss=loss,
        points=100 * (gain - loss) / n,
        p=binomtest(gain, gain + loss).pvalue if gain + loss else 1.0,
        interval=np.percentile(bootstrap * 100 / n, [2.5, 97.5]).tolist(),
    )


def score(folder, pin, forecast):
    path = folder / "inference/panel" / ARCHIVE
    draw.verify_draw(folder, pin)
    # Check every forecast, both depths and all policies before reading labels.
    for _ in sealed(path, forecast, draw.SIZE):
        pass
    draw.verify_bank()
    draw.verify_draw(folder, pin, labels=True)
    cases, info = [json.loads((folder / f).read_bytes()) for f in draw.PRIVATE]
    ids = [i for target in cases for i in target]
    if (
        Counter(map(len, cases)) != {3: 600, 4: 600}
        or len(set(ids)) != draw.ROWS
        or not all(type(i) is int and 0 <= i < draw.BASE for i in ids)
    ):
        raise ValueError("unexpected synthetic groups")
    outputs = []
    audit.setup()
    audit.parse.cache_clear()
    try:
        for case, meta, record in zip(cases, info, sealed(path, forecast, draw.SIZE), strict=True):
            k = len(case)
            low = min(meta["height"]) < 0.1
            if len(meta["height"]) != k or low != meta["stress"]:
                raise ValueError("inconsistent minimum intensity")
            outputs.append((k, low, metrics(k, record, matches(case))))
    finally:
        audit.db.close()
        audit.parse.cache_clear()
    if digest(path) != forecast:
        raise ValueError("prediction changed")
    rows = summarize(outputs)
    return dict(draw=pin, forecast=forecast, primary=primary(rows), groups=rows)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("pin")
    p.add_argument("forecast")
    args = p.parse_args()
    print(json.dumps(score(args.folder, args.pin, args.forecast), sort_keys=True, indent=2))
