"""Post-scoring diagnostics on frozen submissions. Never save reference matches."""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

from scipy.stats import binomtest

from pxrd.expand import audit
from pxrd.report import check, read
from pxrd.search.audit import row_matcher
from pxrd.search.paired import ARMS
from pxrd.search.retry import keys, should_retry

NAMES = ("A", *ARMS)
PAIRS = [(a, "A") for a in ARMS] + [
    ("B80", "B40"),
    ("D80", "D40"),
    ("D40", "B40"),
    ("D80", "B80"),
    ("U80", "B80"),
    ("W80", "U80"),
    ("W80", "B80"),
]


def validate_lists(layers, predictions):
    for name, levels in layers.items():
        chosen = predictions[name]
        if chosen not in levels[len(chosen) - 1]:
            raise ValueError("submission outside retained candidates")
        for k, level in enumerate(levels, 1):
            if len(level) > (40 if name == "A" else int(name[-2:])):
                raise ValueError("shortlist over budget")
            if any(len(row) != k or len(set(row)) != k for row in level):
                raise ValueError("malformed candidate")
            if len(level) != len(set(level)):
                raise ValueError("duplicate combination")
    if "B40" in layers:
        for arm in ("B", "D"):
            if layers[arm + "40"] != [row[:40] for row in layers[arm + "80"]]:
                raise ValueError("40 is not the prefix of 80")


def cases(target, pred, scores):
    probs = read("count_probs.json")
    expected = {sid for sid in target if should_retry(probs[sid])}
    with open("paired.jsonl") as stream:
        trials = {}
        for line in stream:
            sid, paths = json.loads(line)
            if sid in trials or set(paths) != set(ARMS):
                raise ValueError("duplicate case or missing arm")
            trials[sid] = paths
    if set(trials) != expected:
        raise ValueError("retry gate changed")
    seen = set()
    with open("beam.jsonl") as stream:
        for line in stream:
            sid, first = json.loads(line)
            if sid in seen:
                raise ValueError("duplicate beam")
            seen.add(sid)
            chosen = {a: keys(pred[a][sid]) for a in NAMES}
            hits = {a: scores[a][sid] for a in NAMES}
            layers = {"A": [[tuple(s[0]) for s in row] for row in first]}
            if sid in trials:
                for a, levels in trials.pop(sid).items():
                    layers[a] = [list(map(tuple, row)) for row in levels]
            elif len(set(chosen.values())) != 1 or len(set(hits.values())) != 1:
                raise ValueError("non-retried case changed")
            validate_lists(layers, chosen)
            if len({len(row) for row in chosen.values()}) != 1:
                raise ValueError("phase count changed")
            k = len(target[sid])
            rows = {a: v[k - 1] if len(v) >= k else [] for a, v in layers.items()}
            yield target[sid], rows, chosen, hits
    if seen != set(target) or trials:
        raise ValueError("missing beam records")


def diagnose(item, *, names=NAMES, pairs=PAIRS):
    paths, rows, chosen, hits = item
    k = len(paths)
    count_ok = len(chosen["A"]) == k
    works = row_matcher(paths)

    def match(row):
        return works([r + 1 for r in row])

    for a in rows:
        if hits[a] != (count_ok and match(chosen[a])):
            raise ValueError("CIF round trip differs from official score")
    available = {a: hits[a] or any(map(match, level)) for a, level in rows.items()}
    # A retained match already proves DB coverage. Search the whole formula
    # class only for cases where all shortlists missed the reference.
    in_db = any(available.values()) or bool(audit.evaluate(paths)[1]["structure"])
    out = Counter(n=1, retried=int(len(rows) > 1), db=int(in_db), count_ok=int(count_ok))
    for a in names:
        kept = available.get(a, available["A"])
        out[a + "_retained"] = int(kept)
        out[a + "_correct"] = int(hits[a])
        out[a + "_search"] = int(in_db and not kept)
        out[a + "_count"] = int(kept and not count_ok)
        out[a + "_rank"] = int(kept and count_ok and not hits[a])
    for a, b in pairs:
        pair = a + "-" + b
        gain, loss = hits[a] and not hits[b], hits[b] and not hits[a]
        out[pair + "_gain"] = int(gain)
        out[pair + "_loss"] = int(loss)
        out[pair + "_newly_retained_hit"] = int(gain and not available.get(b, available["A"]))
        out[pair + "_dropped_hit"] = int(loss and not available.get(a, available["A"]))
    return k, out


def summarize(row, *, names=NAMES, pairs=PAIRS):
    n = row["n"]
    result = {key: row[key] for key in ("n", "db", "count_ok", "retried")}
    result["outside_db"] = n - row["db"]
    for a in names:
        arm = {
            key: row[a + "_" + key] for key in ("retained", "search", "count", "rank", "correct")
        }
        assert arm["retained"] == arm["count"] + arm["rank"] + arm["correct"]
        assert row["db"] == arm["search"] + arm["retained"]
        result[a] = dict(arm, pct=round(100 * arm["correct"] / n, 4))
    result["paired"] = {}
    for a, b in pairs:
        name = a + "-" + b
        gain, loss = row[name + "_gain"], row[name + "_loss"]
        assert gain - loss == result[a]["correct"] - result[b]["correct"]
        result["paired"][name] = dict(
            gain=gain,
            loss=loss,
            delta_pp=round(100 * (gain - loss) / n, 4),
            newly_retained_hit=row[name + "_newly_retained_hit"],
            dropped_hit=row[name + "_dropped_hit"],
            mcnemar_p_unadjusted=binomtest(gain, gain + loss).pvalue if gain + loss else 1.0,
        )
    return result


def main(workers):
    target = read(audit.ROOT / "target.json")
    pred, scores = {}, {}
    for a in NAMES:
        name = "physics" if a == "A" else "retry_" + a.lower()
        result = read(name + "-results.json")
        pred[a] = read(Path("runs", name, "predictions.json"))
        if pred[a].keys() != target.keys():
            raise ValueError("missing samples")
        check(target, pred[a], result)
        scores[a] = result["samples"]
    totals = {k: Counter() for k in range(1, 5)}
    with Pool(workers, initializer=audit.setup) as pool:
        for k, row in pool.imap_unordered(diagnose, cases(target, pred, scores), chunksize=2):
            totals[k].update(row)
    totals["all"] = sum(totals.values(), Counter())
    print(json.dumps({k: summarize(row) for k, row in totals.items()}, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--workers", type=int, default=4)
    main(**vars(parser.parse_args()))
