"""One offline control view from four aggregate score files only."""

import argparse
import hashlib
import json
import math
from pathlib import Path

import numpy as np

FILES = {
    "extra-trial/score.json": "bce1807f3773840aacdd9979b77fae8da80f668ce2d0231c3dfcb78c820f1d88",
    "precision/extra-tune-full/summary.json": "ed3b34cfa1013ea46fd0b6c7d7304da64d529836cbbabee75c80067a04e8ee4f",
    "precision/extra-tune-miss/summary.json": "268ee9a6175f3740b3c5e479c54411dbc16dab5dde13f883d0afb6a6aa1ace85",
    "precision/extra-tune-cross/summary.json": "03a1ad5a4c811b6699122eeed25c043ca5600aa6ae7b280289874c024a0699cc",
}
DRAW = "c387d43a3367a24368fd8ff439a36ec6b22d2fc71bcdf614efef4d1ee1f8a07f"
PREDICTIONS = "662e361664e20ac4de50fd1c0509dd2794dd412f47747434ea1ec979e87f63bd"
HEIGHT = ("<2", "2-5", "5-10", "10+")
DEPTH = ("3", "4")
BASE = {
    "n",
    "rm",
    "extra",
    "gain",
    "loss",
    "added",
    "over_added",
    "under_rm",
    "under_extra",
    "over_rm",
    "over_extra",
}
PRESENT = BASE | {"parents", "available", "recovered"}
CONTROL = {"n", "previous_ok", "pooled_ok", "gain", "loss", "changed", "replaced_generated"}


def sum_check(total, rows):
    if any(sum(r[k] for r in rows) != v for k, v in total.items()):
        raise ValueError("inconsistent partition")


def check_row(row, spec):
    n = row["n"]
    if (
        row.keys() != spec
        or n <= 0
        or any(type(v) is not int or not 0 <= v <= n for v in row.values())
    ):
        raise ValueError("invalid counts")
    a, b, changed = (
        ("previous_ok", "pooled_ok", "changed") if spec == CONTROL else ("rm", "extra", "added")
    )
    gain, loss = row["gain"], row["loss"]
    if (
        row[a] + gain != row[b] + loss
        or loss > row[a]
        or row[a] + gain > n
        or gain + loss > row[changed]
    ):
        raise ValueError("invalid paired outcomes")
    if spec == CONTROL:
        if row["replaced_generated"] > row[changed]:
            raise ValueError("impossible generated replacement")
        return
    if (
        any(row[k] + row["under_" + k] + row["over_" + k] > n for k in ("rm", "extra"))
        or not gain <= row["under_rm"] - row["under_extra"] <= row["added"] - row["over_added"]
        or loss > row["over_added"]
        or not 0
        <= row["over_extra"] - row["over_rm"]
        <= row["over_added"]
        <= min(row["added"], row["over_extra"])
    ):
        raise ValueError("impossible add-one counts")
    if spec == PRESENT and not (
        row["recovered"] <= row["available"] <= row["parents"] <= row["under_rm"]
        and row["recovered"] <= gain
    ):
        raise ValueError("inconsistent recovery stages")


def verify_pairs(data):
    counts, test = data["counts"], data["primary"]
    if data["draw"] != DRAW or data["predictions"] != PREDICTIONS:
        raise ValueError("unexpected experiment")
    if set(counts) != {"positive", "blank", *DEPTH, *HEIGHT}:
        raise ValueError("unexpected subgroups")
    for k, r in counts.items():
        check_row(r, BASE if k == "blank" else PRESENT)
    main = counts["positive"]
    for keys in (HEIGHT, DEPTH):
        sum_check(main, [counts[k] for k in keys])
    if counts["blank"]["n"] != 400 or any(counts[k]["n"] != 200 for k in DEPTH):
        raise ValueError("unmatched panel sizes")

    rng = np.random.default_rng(20741117)
    draws = np.zeros(10000, dtype=int)
    for key in DEPTH:
        a = counts[key]["gain"]
        b = counts[key]["loss"]
        gains, losses, _ = rng.multinomial(200, [a / 200, b / 200, 1 - (a + b) / 200], 10000).T
        draws += gains - losses
    gain, loss = main["gain"], main["loss"]
    delta = gain - loss
    n = gain + loss
    p = min(1, 2 * sum(math.comb(n, k) for k in range(min(gain, loss) + 1)) / 2**n)
    if (
        test["seed"] != 20741117
        or test["interval_pp"] != (np.percentile(draws, [2.5, 97.5]) / 4).tolist()
        or not math.isclose(test["p"], p, rel_tol=1e-12)
        or test["difference"] != delta
        or test["pp"] != delta / 4
    ):
        raise ValueError("primary statistic mismatch")


def control(rows, expected):
    if set(rows) != {"1", "2", "3", "4", "all"}:
        raise ValueError("unexpected tuning groups")
    for row in rows.values():
        check_row(row, CONTROL)
    strata = [rows[k] for k in "1234"]
    sum_check(rows["all"], strata)
    if [r["n"] for r in strata] != [expected // 2] + [expected // 6] * 3:
        raise ValueError("wrong phase counts")
    return rows


def load(root):
    data = []
    for name, expected in FILES.items():
        raw = (root / name).read_bytes()
        if hashlib.sha256(raw).hexdigest() != expected:
            raise ValueError(f"unregistered aggregate {name}")
        data.append(json.loads(raw))
    pairs, *comparisons = data
    verify_pairs(pairs)
    controls = [control(r, n) for r, n in zip(comparisons, (1200, 1200, 600), strict=True)]
    return dict(pairs=pairs, controls=controls, sha=FILES)


def render(info, output):
    template = Path(__file__).with_suffix(".html").read_text()
    payload = json.dumps(info, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")
    if template.count("@EXTRA@") != 1:
        raise ValueError("invalid report template")
    with output.open("x", encoding="utf-8") as f:
        f.write(template.replace("@EXTRA@", payload))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    render(load(Path.cwd()), args.output)
