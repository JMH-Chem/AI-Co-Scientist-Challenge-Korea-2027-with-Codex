"""Match public triclinic shapes by a common scale before six-component refinement.

The archive uses anonymous site groups. Observed elements are assigned only
at inference, following the existing two-channel intensity screening.
"""

import argparse
import hashlib
import heapq
import json
from collections import Counter
from pathlib import Path

from pxrd.prototypes import alexandria, decorate, isotropic, screen, variants
from pxrd.refit.lineup import digest

DIGEST = "8241285864fe60827f912820a2e53645c9111d141998df1cc1695cf7083e20da"
CAP = 12_288
PER_TYPE = 12
MIN_PEAKS = 8


def representatives(types):
    """Use one representative from each distinct key before taking seconds."""
    for key, entries in sorted(types.items()):
        if key[0] not in (1, 2):
            raise ValueError("expected triclinic space groups only")
        data = json.dumps(key, ensure_ascii=True, separators=(",", ":")).encode()
        priority = hashlib.sha256(data).digest()
        for rank, (_, _, model) in enumerate(variants.diverse(entries, limit=PER_TYPE)):
            if model["family"] != "triclinic":
                raise ValueError("expected a triclinic cell")
            yield rank, priority, key, model


def select(types, cap=CAP):
    if cap < 1:
        raise ValueError("empty triclinic source capacity")
    rows = heapq.nsmallest(cap, representatives(types), key=lambda row: row[:3])
    return [
        dict(model, identifier=f"triclinic-{i:06}", spacegroup=key[0])
        for i, (_, _, key, model) in enumerate(rows)
    ]


def metadata():
    return dict(
        source=alexandria.SOURCE,
        edition=alexandria.EDITION,
        minimum=variants.MINIMUM,
        limit=PER_TYPE,
        cap=CAP,
    )


def distribution(items):
    return dict(
        arity=Counter(str(len(set(m["sites"]))) for m in items),
        groups=Counter(str(m["spacegroup"]) for m in items),
    )


def extract(archive, output):
    if output.exists():
        raise FileExistsError(output)
    types, total, omitted = alexandria.collect(archive, triclinic=True)
    items = select(types)
    if not items:
        raise ValueError("empty triclinic source")
    info = dict(
        **metadata(),
        total=total,
        omitted=omitted,
        accepted=total - sum(omitted.values()),
        types=len(types),
        eligible=len(items),
        **distribution(items),
    )
    with output.open("x") as out:
        json.dump(dict(summary=info, models=items), out, allow_nan=False, separators=(",", ":"))
    print(info, digest(output), flush=True)


def read(path, pin):
    if digest(path) != pin:
        raise ValueError("changed triclinic library")
    doc = json.loads(path.read_bytes())
    info, items = doc["summary"], doc["models"]
    if (
        not 1 <= len(items) <= CAP
        or len(items) != info["eligible"]
        or info["total"] != alexandria.TOTAL
        or info["accepted"] + sum(info["omitted"].values()) != info["total"]
        or not len(items) <= info["accepted"]
        or any(info[k] != v for k, v in (metadata() | distribution(items)).items())
        or any(item["identifier"] != f"triclinic-{i:06}" for i, item in enumerate(items))
    ):
        raise ValueError("inconsistent triclinic library")
    return items


def prepare(items):
    if not items or len({m["identifier"] for m in items}) != len(items):
        raise ValueError("ambiguous or empty triclinic library")
    if any(m["spacegroup"] not in (1, 2) or m["family"] != "triclinic" for m in items):
        raise ValueError("unexpected geometry family")
    return screen.prepare([decorate.from_json(m) for m in items])


def initialize(path):
    global library
    library = prepare(read(path, DIGEST))


def proposals(co, elements, bank, limit=12):
    return isotropic.fixed_shape(co, elements, bank, limit, minimum=MIN_PEAKS)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    extract(args.archive, args.output)
