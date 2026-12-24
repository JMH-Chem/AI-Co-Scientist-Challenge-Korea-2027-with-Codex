"""Aggregate checks after official scoring, isolated from all inference code."""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

from scipy.stats import binomtest

from pxrd.expand import audit
from pxrd.report import read
from pxrd.search.audit import row_matcher
from pxrd.search.retry import keys


def compare(paths, arms, shortlist, scores, prior):
    k = len(paths)
    works = row_matcher(paths)

    def match(row):
        return works([r + 1 for r in row])

    for name, selection in arms.items():
        if scores[name] != (len(selection) == k and match(selection)):
            raise ValueError(f"official scorer mismatch for {name}")
        if len(selection) == k and list(selection) not in shortlist:
            raise ValueError("frozen answer outside candidate list")
    kept = any(scores.values()) or any(map(match, shortlist))
    db_hit = kept or bool(audit.evaluate(paths)[1]["structure"])
    result = Counter(
        total=1,
        database=int(db_hit),
        absent=int(not db_hit),
        retained=int(kept),
        lost=int(db_hit and not kept),
    )
    for name, selection in arms.items():
        same = len(selection) == k
        result[name + "_count_ok"] = int(same)
        result[name + "_count"] = int(kept and not same)
        result[name + "_rank"] = int(kept and same and not scores[name])
        result[name + "_correct"] = int(scores[name])
        result[name + "_under"] = int(len(selection) < k)
        result[name + "_over"] = int(len(selection) > k)
        for old, status in {**prior, **scores}.items():
            if name != old:
                result[name + "_gain_" + old] = int(scores[name] and not status)
                result[name + "_loss_" + old] = int(not scores[name] and status)
    return result


def one(data):
    return len(data[0]), compare(*data)


def cases(path, reference, names, old, results):
    target = read(reference / "target.json")
    answers = {name: read(Path("runs") / name / "predictions.json") for name in names}
    scores = {name: read(results / (name + "-results.json"))["samples"] for name in names}
    previous = {k: read(Path(v))["samples"] for k, v in old.items()}
    for record in [*answers.values(), *scores.values(), *previous.values()]:
        if set(record) != set(target):
            raise ValueError("incomplete submissions or scores")
    seen = set()
    with path.open() as handle:
        for line in handle:
            sid, q = json.loads(line)
            if sid in seen:
                raise ValueError("repeated record")
            seen.add(sid)
            k = len(target[sid])
            rows = q["shortlist"][k - 1] if k <= len(q["shortlist"]) else []
            yield (
                target[sid],
                {a: keys(answers[a][sid]) for a in names},
                rows,
                {a: scores[a][sid] for a in names},
                {a: previous[a][sid] for a in old},
            )
    if seen != set(target):
        raise ValueError("incomplete candidate log")


def main(args):
    audit.ROOT = args.reference
    prior = dict(item.split("=", 1) for item in args.compare)
    if set(args.names).intersection(prior):
        raise ValueError("duplicated comparator")
    tasks = cases(args.fits, args.reference, args.names, prior, args.results)
    stats = {str(k): Counter() for k in (1, 2, 3, 4, "all")}
    with Pool(args.workers, initializer=audit.setup) as workers:
        for k, row in workers.imap_unordered(one, tasks, chunksize=4):
            stats[str(k)].update(row)
            stats["all"].update(row)
    all_stats = stats["all"]
    for name in args.names:
        if (
            all_stats[name + "_count"] + all_stats[name + "_rank"] + all_stats[name + "_correct"]
            != all_stats["retained"]
        ):
            raise ValueError("overlapping diagnoses")
        for old in [*args.names, *prior]:
            if name != old:
                gain = all_stats[name + "_gain_" + old]
                loss = all_stats[name + "_loss_" + old]
                all_stats[name + "_p_" + old] = (
                    float(binomtest(gain, gain + loss).pvalue) if gain + loss else 1.0
                )
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("fits", type=Path)
    parser.add_argument("reference", type=Path)
    parser.add_argument("names", nargs="+")
    parser.add_argument("--compare", nargs="*", default=[])
    parser.add_argument("--workers", type=int, default=4)
    parser.add_argument("--results", type=Path, default=Path("."))
    main(parser.parse_args())
