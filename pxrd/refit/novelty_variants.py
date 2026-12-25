"""Compare a separately frozen J VARIANTS forecast with J REINDEX on 600 draws."""

import argparse
import json
from collections import Counter
from multiprocessing import Pool
from pathlib import Path

import numpy as np

from pxrd.expand import audit
from pxrd.expand.sparse import INDEX
from pxrd.refit import novelty, novelty_index, transfer

ARMS = {"j": (*novelty_index.ARMS["j"], "VARIANTS")}
SCORES = ("score.json", "reindex-score.json", "variants-score.json")
TRANSITIONS = (("", "variants-exact"), ("-missing", "variants-hidden"))


def check_prior(folder, draw, primary, extra):
    path = folder / "reindex.json"
    if transfer.digest(path) != extra or json.loads(path.read_bytes()) != novelty_index.evidence(
        folder, draw, primary
    ):
        raise ValueError("unregistered REINDEX comparison")


def evidence(folder, draw, primary, extra):
    check_prior(folder, draw, primary, extra)
    output = transfer.bank_exports(folder / "j", "j", ["VARIANTS"])
    return {"draw": draw, "primary": primary, "reindex": extra, "j": output}


def freeze(folder, draw, primary, extra):
    if any((folder / name).exists() or (folder / name).is_symlink() for name in SCORES):
        raise ValueError("scoring has already started")
    data = evidence(folder, draw, primary, extra)
    path = folder / "variants.json"
    with path.open("x") as out:
        json.dump(data, out, indent=2)
    return transfer.digest(path)


def evaluate(job):
    groups, counts = novelty_index.evaluate(job)
    for suffix, key in TRANSITIONS:
        if suffix and "missing" not in groups:
            continue
        a, b = "j-REINDEX" + suffix, "j-VARIANTS" + suffix
        if a not in counts or b not in counts:
            raise ValueError("missing paired export")
        counts[key + "-gain"] = int(counts[b] and not counts[a])
        counts[key + "-loss"] = int(counts[a] and not counts[b])
    return groups, counts


def crosscheck(stats, main, previous):
    novelty_index.crosscheck(stats, main)
    if previous.keys() != stats.keys():
        raise ValueError("different REINDEX groups")
    for label, row in stats.items():
        original = {k: v for k, v in row.items() if not k.startswith(("j-VARIANTS", "variants-"))}
        if original != previous[label]:
            raise ValueError("REINDEX counts not reproduced")
        for suffix, key in TRANSITIONS:
            before = row["j-REINDEX" + suffix]
            after = row["j-VARIANTS" + suffix]
            if after - before != row[key + "-gain"] - row[key + "-loss"]:
                raise ValueError("inconsistent VARIANTS counts")


def score(folder, workers, draw, primary, extra, variants, main_sha, previous_sha):
    path = folder / "variants.json"
    if transfer.digest(path) != variants or json.loads(path.read_bytes()) != evidence(
        folder, draw, primary, extra
    ):
        raise ValueError("unregistered VARIANTS comparison")
    transfer.verify_draw(folder, draw)
    main, previous = (folder / name for name in SCORES[:2])
    if transfer.digest(main) != main_sha or transfer.digest(previous) != previous_sha:
        raise ValueError("changed prior scores")
    cases = json.loads((folder / "cases.json").read_bytes())
    markers = json.loads((folder / "groups.json").read_bytes())
    novelty.validate(
        cases, [name for name, _ in markers], len(np.memmap("spans.bin", mode="r", dtype=INDEX))
    )
    ids = [novelty.sid(i) for i in range(transfer.SIZE)]
    jobs = transfer.comparison_jobs(folder, cases, markers, ids, ARMS)
    stats = {}
    with Pool(workers, initializer=audit.setup) as pool:
        for groups, counts in pool.imap(evaluate, jobs, chunksize=2):
            for group in groups:
                stats.setdefault(group, Counter()).update(counts)
    crosscheck(stats, json.loads(main.read_bytes()), json.loads(previous.read_bytes()))
    return stats


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("folder", type=Path)
    p.add_argument("draw")
    p.add_argument("primary")
    p.add_argument("extra")
    p.add_argument("--workers", type=int, default=1)
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument("--freeze", action="store_true")
    action.add_argument("--score", nargs=3, metavar=("VARIANTS_SHA", "MAIN_SHA", "PREVIOUS_SHA"))
    args = p.parse_args()
    if args.freeze:
        print(freeze(args.folder, args.draw, args.primary, args.extra))
    else:
        result = score(args.folder, args.workers, args.draw, args.primary, args.extra, *args.score)
        print(json.dumps(result, indent=2))
