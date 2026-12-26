"""Seal and then evaluate an independent, composition-disjoint J-only study.

Registration checks only public artefacts, manifests and forecast directories.
Only the separate scoring mode is permitted to open synthetic source lists.
"""

import argparse
import json
from collections import Counter, defaultdict
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from pxrd.expand import audit
from pxrd.refit import holdout_draw as draw
from pxrd.refit import novelty, transfer, weak_pairs
from pxrd.refit.lineup import digest

ARMS = ("FB", "WINDOW", "REINDEX", "VARIANTS", "WYCKOFF", "BANDS")
SEED = 20751219
PRIMARY = "BANDS"
CONTROL = "VARIANTS"
FILES = (
    "cases.json",
    "stress.json",
    "inputs/samples.json",
    "inputs/profiles.npz",
    "groups.json",
)


def manifest(folder, path, expected, pin):
    if digest(folder / path) != pin:
        raise ValueError("unexpected manifest hash")
    entries = [row.split("  ") for row in (folder / path).read_text().splitlines()]
    if [name for _, name in entries] != list(expected):
        raise ValueError("unexpected registered paths")
    for sha, name in entries:
        if digest(folder / name) != sha:
            raise ValueError("changed forecast or manifest")


def registration(folder, draw_pin, primary, more):
    if (folder / "j/pxrd-challenge/inputs").resolve(strict=True) != (folder / "inputs").resolve():
        raise ValueError("different observations")
    if digest(folder / "draw.sha256") != draw_pin:
        raise ValueError("wrong draw")
    names = ["draw.sha256", "j/primary.log", *(f"j/runs/j{a.lower()}.sha256" for a in ARMS)]
    manifest(folder, "primary.sha256", names, primary)
    if more:
        second = ["primary.sha256", "j/symprec.log", "j/runs/jsymprec.sha256"]
        manifest(folder, "symprec.sha256", second, more)
    elif (folder / "j/runs/jsymprec.sha256").exists() or (folder / "symprec.sha256").exists():
        raise ValueError("unregistered optional forecast")
    activity = {}
    for phase in ("primary", "symprec") if more else ("primary",):
        text = (folder / f"j/{phase}.log").read_text()
        count = text.count("PXRD_AUDIT_ACTIVE")
        if not count or "PXRD_AUDIT_DENIED" in text or "PXRD_AUDIT_CONFIGURATION_ERROR" in text:
            raise ValueError("inference audit failed")
        activity[phase] = count
    arms = ARMS + (("SYMPREC",) if more else ())
    hashes = transfer.bank_exports(folder / "j", "j", arms)
    return dict(
        draw=draw_pin, primary=primary, additional=more, forecasts=hashes, activity=activity
    )


def paired(job):
    case, _, exports = job
    memberships, counts = novelty.evaluate(job)
    fields = Counter(n=1, phases=len(case))
    old = counts["j-" + CONTROL]
    for key in exports:
        prefix = key.removeprefix("j-")
        ok = counts[key]
        fields[prefix] = ok
        fields[prefix + "_matches"] = counts[key + "-matches"]
        fields[prefix + "_hidden"] = counts[key + "-missing"]
        fields[prefix + "_gain"] = int(ok and not old)
        fields[prefix + "_loss"] = int(old and not ok)
    if "missing" in memberships:
        memberships.append(f"missing-{len(case)}")
        if any(s.endswith("-missing-weak") for s in memberships):
            memberships.append("hidden-weak")
    return memberships, fields


def effect(totals):
    group = totals["missing"]
    rng = np.random.default_rng(SEED)
    distribution = np.zeros(10000, dtype=int)
    for label in ("related", "unseen"):
        for k in range(1, 5):
            item = totals[f"{label}-{k}"]
            n, added, lost = item["n"], item[PRIMARY + "_gain"], item[PRIMARY + "_loss"]
            if not 0 <= added + lost <= n:
                raise ValueError("impossible paired outcomes")
            samples = rng.multinomial(
                n, [added / n, lost / n, (n - added - lost) / n], size=len(distribution)
            )
            distribution += samples[:, 0] - samples[:, 1]
    gain = group[PRIMARY + "_gain"]
    loss = group[PRIMARY + "_loss"]
    lower, upper = np.percentile(distribution, [2.5, 97.5]) * 100 / group["n"]
    return dict(
        reference=CONTROL,
        method=PRIMARY,
        n=group["n"],
        gain=gain,
        loss=loss,
        difference=gain - loss,
        pp=100 * (gain - loss) / group["n"],
        interval_pp=[float(lower), float(upper)],
        p=float(binomtest(gain, gain + loss).pvalue) if gain + loss else 1.0,
        seed=SEED,
    )


def check(totals, arms):
    def reconcile(name, groups):
        combined = Counter()
        for label in groups:
            combined.update(totals[label])
        if combined != Counter(totals[name]):
            raise ValueError("inconsistent strata")

    for (name, k), count in draw.EXPECTED.items():
        cell = totals[f"{name}-{k}"]
        if (cell["n"], cell["phases"]) != (count, count * k):
            raise ValueError("wrong stratum")
    for name in (*novelty.GROUPS, "missing"):
        reconcile(name, [f"{name}-{k}" for k in range(1, 5)])
    reconcile("all", novelty.GROUPS)
    reconcile("missing", ("related", "unseen"))
    for key, row in totals.items():
        for method in arms:
            n, ok = row["n"], row[method]
            gain, loss = row[method + "_gain"], row[method + "_loss"]
            if (
                not 0 <= ok <= n
                or gain + loss > n
                or ok - row[CONTROL] != gain - loss
                or not ok <= row[method + "_matches"] <= row["phases"]
                or not 0 <= row[method + "_hidden"] <= n
            ):
                raise ValueError("inconsistent paired counts")
            if key.startswith(("related", "unseen", "missing", "hidden")):
                if ok > row[method + "_hidden"] or row["FB_hidden"]:
                    raise ValueError("inconsistent hidden phase count")


def score(folder, pin, workers):
    # Run from X, which contains all synthetic reference rows, only after sealing.
    frozen = folder / "frozen.json"
    if digest(frozen) != pin:
        raise ValueError("unregistered prediction set")
    seals = json.loads(frozen.read_bytes())
    if seals != registration(folder, seals["draw"], seals["primary"], seals["additional"]):
        raise ValueError("frozen predictions changed")
    draw.check_catalogue(Path("."), weak_pairs.X)
    manifest(folder, "draw.sha256", FILES, seals["draw"])
    cases = json.loads((folder / "cases.json").read_bytes())
    markers = json.loads((folder / "groups.json").read_bytes())
    draw.validate(cases, [name for name, _ in markers])
    ids = [draw.sid(i) for i in range(draw.SIZE)]
    arms = tuple(seals["forecasts"])
    jobs = transfer.comparison_jobs(folder, cases, markers, ids, {"j": arms})
    totals = defaultdict(Counter)
    with Pool(workers, initializer=audit.setup) as pool:
        for groups, counts in pool.imap(paired, jobs, chunksize=2):
            for group in groups:
                totals[group].update(counts)
    check(totals, arms)
    return dict(frozen=pin, primary=effect(totals), groups=dict(totals))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--workers", type=int, default=1)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--freeze", nargs=2, metavar=("DRAW", "PRIMARY"))
    mode.add_argument("--score", help="registered SHA-256 of frozen.json")
    p.add_argument("--additional", help="predeclared optional forecast manifest digest")
    args = p.parse_args()
    if args.workers < 1 or (args.score and args.additional):
        p.error("invalid scoring arguments")
    folder = args.folder.resolve(strict=True)
    if args.freeze:
        committed = registration(folder, *args.freeze, args.additional)
        path = folder / "frozen.json"
        with path.open("x") as out:
            json.dump(committed, out, indent=2)
        print(digest(path))
    else:
        print(json.dumps(score(folder, args.score, args.workers), allow_nan=False, indent=2))
