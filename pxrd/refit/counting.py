"""Verify public predictions first. Pair the two measurements only in the scorer."""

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
from pxrd.refit import counting_draw as draw
from pxrd.refit import holdout, transfer, weak_pairs
from pxrd.refit.lineup import digest

PRIMARY = ("FB", "BANDS", "REPLACE", "TILT")
METHOD = "ENSEMBLE"
CONTROL = "BANDS"
SEED = 20770439


def decision_files(name):
    return [f"j/{name}-j/{suffix}" for suffix in ("frozen.sha256", "final.jsonl")]


def entries(phase, *, primary=PRIMARY):
    if phase == "primary":
        names = ["draw.sha256", "j/primary.log"]
        names.extend(f"j/runs/j{a.lower()}.sha256" for a in primary)
        names.extend(["j/rm-j.jsonl", "j/balance-j.jsonl"])
        for arm in primary[1:]:
            names.extend(decision_files(arm.lower()))
        return names
    if phase not in ("ensemble", "fine", "branches"):
        raise ValueError("unexpected phase")
    previous = ["primary.sha256"]
    if phase == "branches":
        previous.extend(["fine.sha256", "ensemble.sha256"])
    return [*previous, f"j/{phase}.log", f"j/runs/j{phase}.sha256", *decision_files(phase)]


def verify_fine(log, base, candidate, before, after, *, fine=True):
    from pxrd.prototypes import bands

    if candidate == base:
        if before != after:
            raise ValueError("modified an unchanged prediction")
        return
    bands.validate(log, base, candidate, fine=fine)
    old, new = (
        hashlib.sha256(item["model"]["cif"].encode()).digest() for item in (base, candidate)
    )
    expected = Counter(before)
    if not expected[old]:
        raise ValueError("missing initial structure")
    expected[old] -= 1
    expected[new] += 1
    if expected != Counter(after):
        raise ValueError("incorrect generated replacement or retained co-phase")


def verify_decisions(root, arms, *, ids=None):
    """Check the exact model choice and CIF contents, without any paired metadata."""
    from pxrd.prototypes import branches, ensemble, replace, routed
    from pxrd.refit.changes import compare, signatures
    from pxrd.refit.select import read

    if ids is None:
        ids = [draw.sid(i) for i in range(2 * draw.SIZE)]
    changed = holdout.public_changes(root, ("REPLACE", "TILT", "ENSEMBLE"), ids=ids)
    data, exports = {}, {}
    logs = read(root / "rm-j.jsonl")
    for arm in arms[1:]:
        key = arm.lower()
        data[key] = read(root / f"{key}-j/final.jsonl")
        exports[key] = signatures(root / ("runs/j" + key))
        if list(data[key]) != ids or exports[key].keys() != logs.keys():
            raise ValueError("unexpected forecast identifiers")
        if key in ("fine", "branches", "symprec", "routed"):
            changed[arm] = compare(exports["bands"], exports[key])["changed"]
    protected = replace.protected(data["bands"], read(root / "balance-j.jsonl"))
    for sid in ids:
        log, base = logs[sid], data["bands"][sid]
        for name in ("fine", "symprec"):
            if name in data:
                verify_fine(
                    log,
                    base,
                    data[name][sid],
                    exports["bands"][sid],
                    exports[name][sid],
                    fine=name == "fine",
                )
        for key, selector, names in (
            ("ensemble", ensemble.choose, ("replace", "tilt")),
            ("branches", branches.choose, branches.ARMS),
            ("routed", routed.choose, routed.ARMS),
        ):
            if key in data:
                options = {name: data[name][sid] for name in names}
                src, chosen, _ = selector(log, base, options, protected=sid in protected)
                if chosen != data[key][sid] or exports[key][sid] != exports[src][sid]:
                    raise ValueError("decision or export disagrees with registered combination")
    return changed


def registration(folder, draw_pin, primary, ensemble, fine=None, branches=None):
    if not primary or not ensemble or (branches and not fine):
        raise ValueError("required comparison missing")
    stages = dict(primary=primary, ensemble=ensemble, fine=fine, branches=branches)
    return register_panel(folder, draw_pin, stages, PRIMARY, entries)


def register_panel(folder, draw_pin, stages, initial, paths, *, ids=None):
    """Verify each log, input list, choice and exported CIF before opening a panel."""
    root = folder / "j"
    if (root / "pxrd-challenge/inputs").resolve(strict=True) != (folder / "inputs").resolve():
        raise ValueError("different observations")
    if digest(folder / "draw.sha256") != draw_pin:
        raise ValueError("unexpected draw")
    arms = list(initial)
    activity = {}
    for phase, pin in stages.items():
        path = f"{phase}.sha256"
        if not pin:
            if any(
                p.exists() for p in (folder / path, root / f"runs/j{path}", root / f"{phase}-j")
            ):
                raise ValueError("unregistered optional prediction")
            continue
        if phase != "primary":
            arms.append(phase.upper())
        holdout.manifest(folder, path, paths(phase), pin)
        text = (root / f"{phase}.log").read_text()
        count = text.count("PXRD_AUDIT_ACTIVE")
        if not count or "PXRD_AUDIT_DENIED" in text or "PXRD_AUDIT_CONFIGURATION_ERROR" in text:
            raise ValueError("inference audit failed")
        activity[phase] = count
    forecasts = transfer.bank_exports(root, "j", arms)
    changed = verify_decisions(root, arms, ids=ids)
    return dict(
        draw=draw_pin, stages=stages, forecasts=forecasts, activity=activity, changed=changed
    )


def interval(values, n):
    return (np.percentile(values, [2.5, 97.5]) * 100 / n).tolist()


def effect(joint, totals):
    """Resample intact intensity pairs within each chemistry and phase-count stratum."""
    rng = np.random.default_rng(SEED)
    support = [(lo, hi) for lo in (-1, 0, 1) for hi in (-1, 0, 1)]
    histogram = Counter()
    trials = np.zeros((10000, 2), dtype=int)
    expected = {f"{g}-{k}": n // 2 for (g, k), n in holdout.draw.EXPECTED.items() if g != "common"}
    if set(expected) != set(joint):
        raise ValueError("wrong paired strata")
    for key, n in expected.items():
        freq = joint[key]
        if sum(freq.values()) != n or set(freq) - set(support) or min(freq.values()) < 0:
            raise ValueError("wrong paired outcomes")
        probabilities = [freq[item] / n for item in support]
        trials += rng.multinomial(n, probabilities, size=len(trials)) @ np.asarray(support)
        histogram.update(freq)
    n = sum(histogram.values())
    estimates = []
    for i, exposure in enumerate(draw.COUNTS):
        values = totals[exposure]["missing"]
        gain = sum(v for key, v in histogram.items() if key[i] == 1)
        loss = sum(v for key, v in histogram.items() if key[i] == -1)
        if (n, gain, loss) != (values["n"], values[METHOD + "_gain"], values[METHOD + "_loss"]):
            raise ValueError("paired margins disagree")
        estimates.append(
            dict(
                counts=exposure,
                n=n,
                gain=gain,
                loss=loss,
                difference=gain - loss,
                pp=(gain - loss) * 100 / n,
                interval_pp=interval(trials[:, i], n),
                p=float(binomtest(gain, gain + loss).pvalue) if gain + loss else 1.0,
            )
        )
    delta = estimates[1]["difference"] - estimates[0]["difference"]
    return dict(
        reference=CONTROL,
        method=METHOD,
        seed=SEED,
        primary=estimates[1],
        low=estimates[0],
        interaction=dict(
            n=n,
            difference=delta,
            pp=delta * 100 / n,
            interval_pp=interval(trials[:, 1] - trials[:, 0], n),
        ),
        paired_histogram=[dict(low=lo, high=hi, n=histogram[lo, hi]) for lo, hi in support],
        strata={key: [joint[key][pair] for pair in support] for key in expected},
    )


def aggregate(observations, pairs, arms):
    if len(observations) != draw.SIZE * 2 or sorted(i for pair in pairs for i in pair) != list(
        range(2 * draw.SIZE)
    ):
        raise ValueError("duplicate or missing observation")
    totals = {exposure: defaultdict(Counter) for exposure in draw.COUNTS}
    agreement = defaultdict(
        lambda: {a: Counter(both=0, high_only=0, low_only=0, neither=0) for a in arms}
    )
    joint = defaultdict(Counter)
    for low, high in pairs:
        groups, first = observations[low]
        other, second = observations[high]
        if groups != other or len(set(groups)) != len(groups):
            raise ValueError("unmatched sample strata")
        for exposure, fields in zip(draw.COUNTS, (first, second), strict=True):
            if fields["n"] != 1 or any(fields[a] not in (0, 1) for a in arms):
                raise ValueError("expected per-observation outcomes")
            for group in groups:
                totals[exposure][group].update(fields)
        for group in groups:
            for a in arms:
                label = ("neither", "high_only", "low_only", "both")[2 * first[a] + second[a]]
                agreement[group][a][label] += 1
        if "missing" in groups:
            (cell,) = [
                g for g in groups if g.startswith(("related-", "unseen-")) and g[-1] in "1234"
            ]
            joint[cell][first[METHOD] - first[CONTROL], second[METHOD] - second[CONTROL]] += 1
    for exposure in draw.COUNTS:
        holdout.check(totals[exposure], arms, counting=True)
    low, high = (totals[v] for v in draw.COUNTS)
    for group, stats in agreement.items():
        for arm, row in stats.items():
            if (
                sum(row.values()) != low[group]["n"]
                or low[group]["n"] != high[group]["n"]
                or row["both"] + row["high_only"] != high[group][arm]
                or row["both"] + row["low_only"] != low[group][arm]
            ):
                raise ValueError("inconsistent cross-exposure agreement")
    return dict(effect=effect(joint, totals), groups=totals, agreement=agreement)


def score(folder, pin, workers):
    path = folder / "frozen.json"
    if digest(path) != pin:
        raise ValueError("unregistered counting predictions")
    seals = json.loads(path.read_bytes())
    if seals != registration(folder, seals["draw"], **seals["stages"]):
        raise ValueError("frozen predictions changed")
    holdout.draw.check_catalogue(Path("."), weak_pairs.X)
    holdout.manifest(folder, "draw.sha256", (*holdout.FILES, "pairs.json"), seals["draw"])
    cases, markers, pairs = [
        json.loads((folder / name).read_bytes())
        for name in ("cases.json", "groups.json", "pairs.json")
    ]
    positions = draw.match_pairs(cases, markers, pairs)
    arms = tuple(seals["forecasts"])
    ids = [draw.sid(i) for i in range(2 * draw.SIZE)]
    jobs = transfer.comparison_jobs(folder, cases, markers, ids, {"j": arms})
    with Pool(workers, initializer=audit.setup) as pool:
        observations = list(pool.imap(partial(holdout.paired, control=CONTROL), jobs, chunksize=2))
    return dict(frozen=pin, **aggregate(observations, positions, arms))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("--workers", type=int, default=1)
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument("--freeze", nargs=3, metavar=("DRAW", "PRIMARY", "ENSEMBLE"))
    action.add_argument("--score", help="registered digest of frozen.json")
    p.add_argument("--fine", help="optional FINE manifest digest")
    p.add_argument("--branches", help="optional BRANCHES manifest digest")
    args = p.parse_args()
    if args.workers < 1 or (args.score and (args.fine or args.branches)):
        p.error("invalid scoring arguments")
    folder = args.folder.resolve(strict=True)
    if args.freeze:
        result = registration(folder, *args.freeze, args.fine, args.branches)
        path = folder / "frozen.json"
        with path.open("x") as out:
            json.dump(result, out, indent=2, allow_nan=False)
        print(digest(path))
    else:
        print(json.dumps(score(folder, args.score, args.workers), allow_nan=False, indent=2))
