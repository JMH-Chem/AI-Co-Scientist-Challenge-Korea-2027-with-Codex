"""Validate paired margins and measured CPU components for the synthetic study."""

import argparse
import hashlib
import json
import math
import re
from pathlib import Path

from pxrd.search import feature_predict as experiment
from pxrd.search import feature_score as evaluation

GROUPS = ("all", "3", "4", "weak", "other")
ARMS = experiment.ARMS
PAIRS = tuple(("-".join(p), *p) for p in evaluation.PAIRS)
KEYS = {"retained", "top", "empty"}


def count(x, n):
    return type(x) is int and 0 <= x <= n


def verify_table(table):
    """Ensure every two-by-two paired table has feasible cells."""
    if set(table) != {"n", "totals", "retained", "top"} or set(table["totals"]) != set(ARMS):
        raise ValueError("unexpected trial statistics")
    n = table["n"]
    if not count(n, 1200):
        raise ValueError("invalid sample size")
    for values in table["totals"].values():
        if (
            set(values) != KEYS
            or not all(count(v, n) for v in values.values())
            or not values["top"] <= values["retained"] <= n - values["empty"]
        ):
            raise ValueError("impossible count of successful mixtures")
    for what in ("retained", "top"):
        if set(table[what]) != {name for name, _, _ in PAIRS}:
            raise ValueError("unexpected pair list")
        for key, left, right in PAIRS:
            record = table[what][key]
            if set(record) != {"gain", "loss"} or not all(count(v, n) for v in record.values()):
                raise ValueError("invalid pair")
            a = table["totals"][left][what]
            b = table["totals"][right][what]
            g, loss = record["gain"], record["loss"]
            if a - g != b - loss or g > min(a, n - b) or loss > min(b, n - a):
                raise ValueError("infeasible paired margins")
            if key in {"B80-B40", "D80-D40"} and what == "retained" and loss:
                raise ValueError("a longer prefix lost a retained candidate")
    for prefix in ("B", "D"):
        a, b = (table["totals"][prefix + level] for level in ("40", "80"))
        if a["empty"] != b["empty"]:
            raise ValueError("inconsistent empty lists")


def add_up(all_rows, left, right):
    if isinstance(all_rows, dict):
        for key, value in all_rows.items():
            add_up(value, left[key], right[key])
    elif left + right != all_rows:
        raise ValueError("subgroup counts do not sum to total")


def verify(result):
    if set(result) != {"draw", "forecast", "primary", "groups"} or not all(
        re.fullmatch("[0-9a-f]{64}", result[k]) for k in ("draw", "forecast")
    ):
        raise ValueError("unexpected aggregate keys or digests")
    tables = result["groups"]
    if set(tables) != set(GROUPS) or [tables[k]["n"] for k in GROUPS[:3]] != [1200, 600, 600]:
        raise ValueError("incomplete study groups")
    for table in tables.values():
        verify_table(table)
    add_up(tables["all"], tables["3"], tables["4"])
    add_up(tables["all"], tables["weak"], tables["other"])
    if result["primary"] != evaluation.primary(tables):
        raise ValueError("primary test does not match the signed counts")


def checked(path, pin):
    raw = path.read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError("unregistered file")
    return raw


def extract_cost(log, prediction):
    expected = {"initial", "instrument"}
    expected.update(f"search_{name}" for name in ("B40", *experiment.LEARNED, "U80", "W80"))
    expected.update(f"select_{name}" for name in ARMS)
    keys = [row for row in log.splitlines() if row.startswith("CPU seconds ")]
    seals = [row for row in log.splitlines() if row.startswith(experiment.ARCHIVE)]
    if (
        len(keys) != 1
        or seals != [f"{experiment.ARCHIVE} {prediction}"]
        or "PXRD_AUDIT_ACTIVE " not in log
        or "PXRD_AUDIT_DENIED" in log
        or "PXRD_AUDIT_CONFIGURATION_ERROR" in log
    ):
        raise ValueError("unverified cost measurement")
    cost = json.loads(keys[0].removeprefix("CPU seconds "))
    if set(cost) != expected or not all(
        type(c) in (float, int) and math.isfinite(c) and c >= 0 for c in cost.values()
    ):
        raise ValueError("missing or invalid CPU times")
    return cost


def write(source, pin, log, log_pin, output):
    data = json.loads(checked(source, pin))
    verify(data)
    cpu = extract_cost(checked(log, log_pin).decode(), data["forecast"])
    record = dict(data, cpu=cpu, arms=ARMS, pairs=PAIRS, digest=pin, log=log_pin)
    body = json.dumps(record, allow_nan=False, separators=(",", ":"))
    template = Path(__file__).with_name("weak_features.html").read_text()
    if template.count("__PAYLOAD__") != 1:
        raise ValueError("invalid HTML template")
    with output.open("x") as f:
        f.write(template.replace("__PAYLOAD__", body.replace("<", r"\u003c")))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("source", type=Path)
    parser.add_argument("pin")
    parser.add_argument("log", type=Path)
    parser.add_argument("log_pin")
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    write(args.source, args.pin, args.log, args.log_pin, args.output)
