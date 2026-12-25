"""Audit the registered aggregate panel and export one self-contained comparison."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

from pxrd.refit import weak_pairs as wp
from pxrd.refit import weak_pairs_score as score

COMMON = {"n", "exact", "under", "over"}


def verify_counts(row, n, power, low):
    targets = {"certain", "ambiguous"} if power else {"absent_fp"}
    if (
        set(row) != COMMON | targets
        or row["n"] != n
        or not all(type(v) is int and 0 <= v <= n for v in row.values())
        or row["exact"] + row["under"] + row["over"] > n
        or (low == 4 and power and row["over"])
    ):
        raise ValueError("invalid measurement counts")
    if power:
        if row["certain"] < row["exact"] or row["certain"] + row["ambiguous"] > n:
            raise ValueError("incorrect matching bounds")
    elif row["exact"] + row["absent_fp"] > n:
        raise ValueError("a correct blank cannot include the distinct target formula")


def verify_primary(primary, tables):
    """Reconstitute the paired statistic from counts at each height and block histograms."""
    n = wp.N
    if set(primary) != {"n", "gain", "loss", "delta", "delta_pp", "ci_pp", "p", "histogram"}:
        raise ValueError("unknown paired statistic")
    if set(primary["histogram"]) != {"3", "4"}:
        raise ValueError("missing phase count")
    changes, delta_max = [], 0
    for j in ("3", "4"):
        hist = primary["histogram"][j]
        if (
            set(hist) != {str(d) for d in range(-2, 3)}
            or any(type(v) is not int or v < 0 for v in hist.values())
            or sum(hist.values()) != n // 2
        ):
            raise ValueError("invalid block histogram")
        diffs = [v for v in range(-2, 3) for _ in range(hist[str(v)])]
        changes.extend(diffs)
        delta_max += hist["0"]
        pairs = [tables[f"shared-{h}-k{j}"] for h in (1, 3)]
        if sum(diffs) != sum(t["F"]["exact"] - t["RM"]["exact"] for t in pairs):
            raise ValueError("paired differences inconsistent with aggregate hits")
    # The two gains/losses within a block can cancel. This can happen only at zero.
    a, b = primary["gain"], primary["loss"]
    minimum = sum(abs(v) for v in changes)
    bounds = primary["ci_pp"]
    if (
        primary["n"] != 2 * n
        or type(a) is not int
        or type(b) is not int
        or min(a, b) < 0
        or not minimum <= a + b <= minimum + 2 * delta_max
        or primary["delta"] != a - b
        or primary["delta"] != sum(changes)
        or primary["delta_pp"] != 100 * sum(changes) / (2 * n)
        or primary["p"] != score.exact_p(changes)
        or len(bounds) != 2
        or not -100 <= bounds[0] <= bounds[1] <= 100
    ):
        raise ValueError("incorrect primary comparison")


def verify(data):
    if set(data) != {"groups", "primary"}:
        raise ValueError("expected only public aggregate fields")
    tables = data["groups"]
    cells = {f"{c}-{h}": h for c, h in wp.CONDITIONS}
    expected = {name + suffix for name in cells for suffix in ("", "-k3", "-k4")}
    if set(tables) != expected | {"all"} or any(
        set(row) != set(score.ARMS) for row in tables.values()
    ):
        raise ValueError("unexpected methods or conditions")
    for arm in score.ARMS:
        total = Counter()
        for name, h in cells.items():
            pooled = tables[name][arm]
            verify_counts(pooled, wp.N, h, None)
            subtotal = Counter()
            for k in (3, 4):
                row = tables[f"{name}-k{k}"][arm]
                verify_counts(row, wp.N // 2, h, k)
                subtotal.update(row)
            if dict(subtotal) != pooled:
                raise ValueError("phase count strata do not add up")
            total.update(pooled)
        if dict(total) != tables["all"][arm]:
            raise ValueError("panel total disagrees with measurements")
    verify_primary(data["primary"], tables)


def write(source, pin, output):
    raw = source.read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError("unregistered aggregates")
    data = json.loads(raw)
    verify(data)
    payload = json.dumps(dict(data, digest=pin, methods=score.ARMS), allow_nan=False)
    template = Path(__file__).with_name("weak_pairs.html").read_text()
    if template.count("__PANEL__") != 1:
        raise ValueError("invalid report template")
    with output.open("x") as stream:
        stream.write(template.replace("__PANEL__", payload.replace("<", r"\u003c")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("pin")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write(args.source, args.pin, args.output)
