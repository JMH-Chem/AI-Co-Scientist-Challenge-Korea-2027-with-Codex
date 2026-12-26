"""Seal and then evaluate an independent, composition-disjoint J-only study.

Registration checks only public artefacts, manifests and forecast directories.
Only the separate scoring mode is permitted to open synthetic source lists.
"""

import argparse
import hashlib
import json
from collections import Counter, defaultdict
from functools import partial
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.stats import binomtest

from pxrd.expand import audit
from pxrd.refit import holdout_draw as draw
from pxrd.refit import novelty, oblique_draw, transfer, weak_pairs
from pxrd.refit.lineup import digest

ARMS = ("FB", "WINDOW", "REINDEX", "VARIANTS", "WYCKOFF", "BANDS")
OBLIQUE = ("FB", "BANDS", "TILT")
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


def registration(folder, draw_pin, primary, more, *, oblique=False):
    if (folder / "j/pxrd-challenge/inputs").resolve(strict=True) != (folder / "inputs").resolve():
        raise ValueError("different observations")
    if digest(folder / "draw.sha256") != draw_pin:
        raise ValueError("wrong draw")
    arms = OBLIQUE if oblique else ARMS
    optional = "inclined" if oblique else "symprec"
    names = ["draw.sha256", "j/primary.log", *(f"j/runs/j{a.lower()}.sha256" for a in arms)]
    if oblique:
        names.extend(
            ["j/rm-j.jsonl", "j/balance-j.jsonl", "j/bands-j/final.jsonl", "j/tilt-j/final.jsonl"]
        )
    manifest(folder, "primary.sha256", names, primary)
    if more:
        second = ["primary.sha256", f"j/{optional}.log", f"j/runs/j{optional}.sha256"]
        if oblique:
            second.append("j/inclined-j/final.jsonl")
        manifest(folder, f"{optional}.sha256", second, more)
        arms += (optional.upper(),)
    elif (folder / f"j/runs/j{optional}.sha256").exists() or (
        folder / f"{optional}.sha256"
    ).exists():
        raise ValueError("unregistered optional forecast")
    activity = {}
    for phase in ("primary", optional) if more else ("primary",):
        text = (folder / f"j/{phase}.log").read_text()
        count = text.count("PXRD_AUDIT_ACTIVE")
        if not count or "PXRD_AUDIT_DENIED" in text or "PXRD_AUDIT_CONFIGURATION_ERROR" in text:
            raise ValueError("inference audit failed")
        activity[phase] = count
    hashes = transfer.bank_exports(folder / "j", "j", arms)
    result = dict(
        draw=draw_pin, primary=primary, additional=more, forecasts=hashes, activity=activity
    )
    if oblique:
        result["public_changes"] = public_changes(folder / "j", arms[2:])
    return result


def public_changes(root, arms, *, ids=None):
    """Independently verify the changed structures before opening the source list."""
    from pxrd.prototypes import replace
    from pxrd.prototypes.priority import validate_decisions
    from pxrd.refit.changes import compare, signatures
    from pxrd.refit.select import read

    logs = read(root / "rm-j.jsonl")
    bands = read(root / "bands-j/final.jsonl")
    protected = replace.protected(bands, read(root / "balance-j.jsonl"))
    before = signatures(root / "runs/jbands")
    if ids is None:
        ids = [oblique_draw.sid(i) for i in range(oblique_draw.SIZE)]
    if list(bands) != ids or logs.keys() != bands.keys() or before.keys() != bands.keys():
        raise ValueError("wrong public baseline")
    result = {}
    for arm in arms:
        name = arm.lower()
        current = read(root / f"{name}-j/final.jsonl")
        after = signatures(root / ("runs/j" + name))
        delta = compare(before, after)
        if list(current) != ids or delta["count_changed"]:
            raise ValueError("changed mixture size or order")
        for sid, item in current.items():
            base = bands[sid]
            validate_decisions(logs[sid], base, item)
            if item == base:
                if before[sid] != after[sid]:
                    raise ValueError("modified an unchanged prediction")
            else:
                if sid in protected:
                    raise ValueError("changed a protected public prediction")
                replace.validate(logs[sid], base, item)
                if (Counter(after[sid]) - Counter(before[sid])).total() > 1:
                    raise ValueError("changed multiple structures")
                if hashlib.sha256(item["model"]["cif"].encode()).digest() not in after[sid]:
                    raise ValueError("missing generated structure in export")
        result[arm] = delta["changed"]
    return result


def paired(job, *, control=CONTROL):
    case, _, exports = job
    memberships, counts = novelty.evaluate(job, baseline="j-" + control)
    fields = Counter(n=1, phases=len(case))
    old = counts["j-" + control]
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


def effect(totals, *, oblique=False):
    primary, control, seed = ("TILT", "BANDS", 20761231) if oblique else (PRIMARY, CONTROL, SEED)
    return paired_effect(totals, primary, control, seed, oblique=oblique)


def paired_effect(totals, primary, control, seed, *, oblique=False):
    """Paired complete recovery in the missing-source strata."""
    group = totals["missing"]
    rng = np.random.default_rng(seed)
    distribution = np.zeros(10000, dtype=int)
    for label in ("missing",) if oblique else ("related", "unseen"):
        for k in range(1, 5):
            item = totals[f"{label}-{k}"]
            n, added, lost = item["n"], item[primary + "_gain"], item[primary + "_loss"]
            if n < 1 or min(added, lost) < 0 or added + lost > n:
                raise ValueError("impossible paired outcomes")
            samples = rng.multinomial(
                n, [added / n, lost / n, (n - added - lost) / n], size=len(distribution)
            )
            distribution += samples[:, 0] - samples[:, 1]
    gain = group[primary + "_gain"]
    loss = group[primary + "_loss"]
    lower, upper = np.percentile(distribution, [2.5, 97.5]) * 100 / group["n"]
    return dict(
        reference=control,
        method=primary,
        n=group["n"],
        gain=gain,
        loss=loss,
        difference=gain - loss,
        pp=100 * (gain - loss) / group["n"],
        interval_pp=[float(lower), float(upper)],
        p=float(binomtest(gain, gain + loss).pvalue) if gain + loss else 1.0,
        seed=seed,
    )


def check(totals, arms, *, oblique=False, counting=False):
    def reconcile(name, groups):
        combined = Counter()
        for label in groups:
            combined.update(totals[label])
        if combined != Counter(totals[name]):
            raise ValueError("inconsistent strata")

    expected = draw.EXPECTED
    control = CONTROL
    if counting:
        if oblique:
            raise ValueError("incompatible designs")
        expected = {key: value // 2 for key, value in expected.items()}
        control = "BANDS"
    if oblique:
        expected = {
            (g, k): v for g, counts in oblique_draw.DEPTHS.items() for k, v in enumerate(counts, 1)
        }
        control = "BANDS"
    for (name, k), count in expected.items():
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
                or ok - row[control] != gain - loss
                or not ok <= row[method + "_matches"] <= row["phases"]
                or not 0 <= row[method + "_hidden"] <= n
            ):
                raise ValueError("inconsistent paired counts")
            if key.startswith(("related", "unseen", "missing", "hidden")):
                if ok > row[method + "_hidden"] or row["FB_hidden"]:
                    raise ValueError("inconsistent hidden phase count")


def score(folder, pin, workers, *, oblique=False):
    # Run from X, which contains all synthetic reference rows, only after sealing.
    frozen = folder / "frozen.json"
    if digest(frozen) != pin:
        raise ValueError("unregistered prediction set")
    seals = json.loads(frozen.read_bytes())
    if seals != registration(
        folder, seals["draw"], seals["primary"], seals["additional"], oblique=oblique
    ):
        raise ValueError("frozen predictions changed")
    draw.check_catalogue(Path("."), weak_pairs.X)
    manifest(folder, "draw.sha256", FILES, seals["draw"])
    cases = json.loads((folder / "cases.json").read_bytes())
    markers = json.loads((folder / "groups.json").read_bytes())
    design = oblique_draw if oblique else draw
    design.validate(cases, [name for name, _ in markers])
    ids = [design.sid(i) for i in range(design.SIZE)]
    arms = tuple(seals["forecasts"])
    jobs = transfer.comparison_jobs(folder, cases, markers, ids, {"j": arms})
    totals = defaultdict(Counter)
    with Pool(workers, initializer=audit.setup) as pool:
        evaluate = partial(paired, control="BANDS") if oblique else paired
        for groups, counts in pool.imap(evaluate, jobs, chunksize=2):
            for group in groups:
                totals[group].update(counts)
    check(totals, arms, oblique=oblique)
    return dict(frozen=pin, primary=effect(totals, oblique=oblique), groups=dict(totals))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--workers", type=int, default=1)
    mode = p.add_mutually_exclusive_group(required=True)
    mode.add_argument("--freeze", nargs=2, metavar=("DRAW", "PRIMARY"))
    mode.add_argument("--score", help="registered SHA-256 of frozen.json")
    p.add_argument("--additional", help="predeclared optional forecast manifest digest")
    p.add_argument("--oblique", action="store_true", help="separate 600-case monoclinic design")
    args = p.parse_args()
    if args.workers < 1 or (args.score and args.additional):
        p.error("invalid scoring arguments")
    folder = args.folder.resolve(strict=True)
    if args.freeze:
        committed = registration(folder, *args.freeze, args.additional, oblique=args.oblique)
        path = folder / "frozen.json"
        with path.open("x") as out:
            json.dump(committed, out, indent=2)
        print(digest(path))
    else:
        print(
            json.dumps(
                score(folder, args.score, args.workers, oblique=args.oblique),
                allow_nan=False,
                indent=2,
            )
        )
