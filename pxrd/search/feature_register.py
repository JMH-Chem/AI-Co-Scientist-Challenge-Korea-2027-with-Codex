"""Compare five frozen feature runs to the earlier submissions without scoring."""

import argparse
import json
from pathlib import Path

from pxrd.refit import lineup, prior, retry_pack
from pxrd.refit.changes import signatures
from pxrd.refit.report import read
from pxrd.refit.select import read as read_jsonl
from pxrd.search.feature_development import ARMS, CONTROLS, NEW, RETRIED
from pxrd.search.retry import keys, should_retry

FOLDER = Path("devfeatures")
REGISTRY = "05f40db074bd16d5f5d7e72e1877d34550e0f6933960172a71910324c125eb8f"
INPUTS = "517dbc016e5936b100c3e7e72167f370435940608c9b00cbca0b0c5b41dd5092"
PAIRED = "f05c2bf6ccd49fc9539a583b6a02139d76783a982d0d456a83802bfef2694ca5"


def name(arm):
    if arm not in ARMS:
        raise ValueError("unregistered feature method")
    return "retry_" + arm.lower()


def verify_inputs():
    manifest = FOLDER / "inputs.sha256"
    if lineup.digest(manifest) != INPUTS:
        raise ValueError("changed feature input manifest")
    for line in manifest.read_text().splitlines():
        digest, path = line.split("  ")
        if lineup.digest(FOLDER / path) != digest:
            raise ValueError("changed feature study input")


def frozen(pin):
    manifest = FOLDER / "frozen.sha256"
    if lineup.digest(manifest) != pin or manifest.is_symlink():
        raise ValueError("changed joint feature freeze")
    verify_inputs()
    digests = {arm: lineup.check(FOLDER, name(arm), name(arm)) for arm in ARMS}
    text = "".join(f"{digest}  runs/{name(arm)}.sha256\n" for arm, digest in digests.items())
    if manifest.read_text() != text:
        raise ValueError("inconsistent feature freeze")
    for arm in ARMS:
        lines = (FOLDER / "runs" / (name(arm) + ".sha256")).read_text().splitlines()
        if [line.split("  ")[1] for line in lines[:2]] != ["inputs.sha256", "feature-paths.jsonl"]:
            raise ValueError("missing feature paths or common inputs")
    return digests


def verify_paths(earlier, paths, chosen, baseline, probs):
    ids = set(baseline)
    if (
        set(probs) != ids
        or tuple(chosen) != ARMS
        or any(set(rows) != ids for rows in chosen.values())
        or list(earlier) != list(paths)
        or set(paths) != {sid for sid in ids if should_retry(probs[sid])}
    ):
        raise ValueError("inconsistent retry populations")
    for sid, initial in baseline.items():
        n = len(initial)
        if any(len(rows[sid]) != n for rows in chosen.values()):
            raise ValueError("changed phase count")
        if sid not in paths:
            if any(rows[sid] != initial for rows in chosen.values()):
                raise ValueError("changed a non-retried prediction")
            continue
        trials = paths[sid]
        if tuple(trials) != ARMS or any(earlier[sid][a] != trials[a] for a in CONTROLS):
            raise ValueError("B40 or D40 shortlist changed")
        for arm, levels in trials.items():
            if not 1 <= n <= len(levels) <= 4 or list(keys(chosen[arm][sid])) not in levels[n - 1]:
                raise ValueError("invalid selection")
            for k, level in enumerate(levels, 1):
                if not 1 <= len(level) <= 40 or len(set(map(tuple, level))) != len(level):
                    raise ValueError("shortlist budget or uniqueness changed")
                for row in level:
                    if (
                        len(row) != k
                        or len(set(row)) != k
                        or any(type(v) is not int or not 0 <= v < 3983209 for v in row)
                    ):
                        raise ValueError("invalid public row")


def check_controls():
    old = Path("paired.jsonl")
    if (
        lineup.digest(old) != PAIRED
        or lineup.digest(Path("runs/frozen.sha256")) != retry_pack.FREEZE
    ):
        raise ValueError("unexpected baseline")
    paths = read_jsonl(FOLDER / "feature-paths.jsonl")
    if len(paths) != RETRIED:
        raise ValueError("incomplete retries")
    chosen = {a: read(FOLDER / "runs" / name(a) / "predictions.json") for a in ARMS}
    verify_paths(
        read_jsonl(old),
        paths,
        chosen,
        read(FOLDER / "runs/physics/predictions.json"),
        read(FOLDER / "count_probs.json"),
    )
    for arm in CONTROLS:
        folder = retry_pack.source(arm)
        if (folder / "predictions.json").read_bytes() != (
            FOLDER / folder / "predictions.json"
        ).read_bytes() or signatures(folder) != signatures(FOLDER / folder):
            raise ValueError("control submission changed")


def register(registry, pin):
    digests = frozen(pin)
    check_controls()
    earlier = {
        f"registry-{i}": signatures(path)
        for i, path in enumerate(prior.locations(Path("."), registry, REGISTRY), 1)
    }
    options = {arm: signatures(FOLDER / "runs" / name(arm)) for arm in NEW}
    if len(earlier) != 111 or any(len(rows) != 2000 for rows in options.values()):
        raise ValueError("incomplete development comparison")
    result = lineup.decide(earlier, options)
    if frozen(pin) != digests or lineup.digest(registry) != REGISTRY:
        raise ValueError("feature files changed during registration")
    return dict(registry=REGISTRY, frozen=pin, submissions=digests, decisions=result)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("registry", type=Path)
    p.add_argument("pin")
    args = p.parse_args()
    print(json.dumps(register(args.registry, args.pin), indent=2))
