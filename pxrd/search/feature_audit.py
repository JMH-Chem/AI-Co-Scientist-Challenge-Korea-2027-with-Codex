"""Post-score retention and paired differences on the original development set."""

import argparse
import json
from collections import Counter
from functools import partial
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.expand import audit
from pxrd.refit import retry_grade, retry_pack
from pxrd.report import check, read
from pxrd.search import feature_register as study
from pxrd.search import paired_audit
from pxrd.search.retry import keys

PRIMARY = ("D40", "D0")
PAIRS = (PRIMARY, ("C40", "C0"), ("C40", "B40"), ("D40", "B40"), ("D40", "C40"))


def strata_interval(totals):
    """Paired resampling in each phase-count stratum, in percentage points."""
    rng = np.random.default_rng(20761213)
    counts = np.zeros(10000, dtype=int)
    total = 0
    for k in range(1, 5):
        row = totals[k]
        n = row["n"]
        gain, loss = row["D40-D0_gain"], row["D40-D0_loss"]
        if n < 1 or min(gain, loss, n - gain - loss) < 0:
            raise ValueError("invalid paired frequencies")
        resampled = rng.multinomial(n, [gain / n, loss / n, (n - gain - loss) / n], len(counts))
        counts += resampled[:, 0] - resampled[:, 1]
        total += n
    return np.percentile(counts * 100.0 / total, [2.5, 97.5]).tolist()


def inputs(target, names):
    paths = study.read_jsonl(study.FOLDER / "feature-paths.jsonl")
    found = set()
    with Path("beam.jsonl").open() as stream:
        for line in stream:
            sid, levels = json.loads(line)
            if sid in found or sid not in target:
                raise ValueError("invalid baseline identifiers")
            found.add(sid)
            k = len(target[sid])
            rows = {"A": [tuple(s[0]) for s in levels[k - 1]] if len(levels) >= k else []}
            if sid in paths:
                records = paths.pop(sid)
                for arm in names[1:]:
                    v = records[arm]
                    rows[arm] = [tuple(x) for x in v[k - 1]] if len(v) >= k else []
            yield sid, rows
    if paths or found != set(target):
        raise ValueError("missing observations")


def cases(target, names, submissions, scores):
    for sid, rows in inputs(target, names):
        chosen = {a: keys(submissions[a][sid]) for a in names}
        hits = {a: scores[a][sid] for a in names}
        if len({len(v) for v in chosen.values()}) != 1:
            raise ValueError("different phase counts")
        if len(rows) == 1 and (len(set(chosen.values())) != 1 or len(set(hits.values())) != 1):
            raise ValueError("unchanged cases scored differently")
        yield target[sid], rows, chosen, hits


def diagnose(item, *, names, pairs):
    k, row = paired_audit.diagnose(item, names=names, pairs=pairs)
    for a, b in pairs:
        x, y = row[a + "_retained"], row[b + "_retained"]
        row[f"{a}-{b}_keep_gain"] = int(x > y)
        row[f"{a}-{b}_keep_loss"] = int(x < y)
    return k, row


def summary(row, *, names, pairs):
    data = paired_audit.summarize(row, names=names, pairs=pairs)
    for a, b in pairs:
        label = f"{a}-{b}"
        gain, loss = row[label + "_keep_gain"], row[label + "_keep_loss"]
        if gain - loss != data[a]["retained"] - data[b]["retained"]:
            raise ValueError("inconsistent retention change")
        data["paired"][label].update(keep_gain=gain, keep_loss=loss)
    return data


def run(pin, workers):
    root = study.FOLDER
    registration = root / "registration.json"
    if study.lineup.digest(registration) != pin:
        raise ValueError("unexpected pre-scoring registration")
    plan = study.read(registration)
    if study.frozen(plan["frozen"]) != plan["submissions"] or plan["registry"] != study.REGISTRY:
        raise ValueError("inconsistent forecasts")
    study.check_controls()
    extra = tuple(arm for arm in study.NEW if plan["decisions"][arm]["action"] == "score")
    names = ("A", *study.CONTROLS, *extra)
    pairs = tuple((a, b) for a, b in PAIRS if a in names and b in names)
    old = retry_grade.expected()
    target = read(audit.ROOT / "target.json")
    predictions, scores, digests = {}, {}, {}
    for arm in names:
        folder = root / "runs" / study.name(arm) if arm in extra else retry_pack.source(arm)
        path = folder.parent.parent / (folder.name + "-results.json")
        if arm in old:
            retry_grade.result(path, old[arm])
        digests[arm] = study.lineup.digest(path)
        result = read(path)
        pred = read(folder / "predictions.json")
        if pred.keys() != target.keys():
            raise ValueError("incomplete submission")
        check(target, pred, result)
        scores[arm] = result["samples"]
        predictions[arm] = pred
    totals = {k: Counter() for k in range(1, 5)}
    apply = partial(diagnose, names=names, pairs=pairs)
    with Pool(workers, initializer=audit.setup) as pool:
        for k, row in pool.imap_unordered(
            apply, cases(target, names, predictions, scores), chunksize=2
        ):
            totals[k].update(row)
    totals["all"] = sum(totals.values(), Counter())
    totals["multi34"] = totals[3] + totals[4]
    if totals["all"]["retried"] != study.RETRIED:
        raise ValueError("incorrect retry count")
    interval = strata_interval(totals) if PRIMARY in pairs else None
    return dict(
        registration=pin,
        official=digests,
        primary_95_pp=interval,
        comparison={k: summary(row, names=names, pairs=pairs) for k, row in totals.items()},
    )


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("registration")
    p.add_argument("--workers", type=int, default=1)
    args = p.parse_args()
    print(json.dumps(run(args.registration, args.workers), indent=2, allow_nan=False))
