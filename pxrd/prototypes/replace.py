"""One weak public phase can change, subject to evidence outside two intervals.

The ceiling control has the same search, screening and final choice. Neither
arm revisits scenarios in which BANDS already submitted a generated phase.
"""

import math
from functools import partial
from types import SimpleNamespace

from pxrd.prototypes import ablation, adequacy, bands, cells, ortho, variants, wyckoff


def libraries(axis, rect, extra, catalogue):
    cells.initialize(axis)
    ortho.initialize(rect)
    families = (
        cells,
        ortho,
        *variants.libraries(extra),
        *wyckoff.libraries(catalogue, wyckoff.DIGEST),
    )
    if len(families) != 6:
        raise ValueError("expected six geometry families")
    return tuple(
        SimpleNamespace(proposals=partial(f.proposals, peak_limit=24), library=f.library)
        for f in families
    )


def protected(frozen, fallback):
    """FB can use other rows than the original public fit, so leave these intact."""
    if not frozen or frozen.keys() != fallback.keys():
        raise ValueError("unmatched fallback")
    preserve = set()
    for sid, base in frozen.items():
        original = base["original"]
        choice = fallback[sid]
        rows = choice["balanced"]
        if (
            original != choice["original"]
            or len(rows) != len(original)
            or len(set(rows)) != len(original)
            or min(rows) < 0
        ):
            raise ValueError("invalid public fallback")
        if set(rows) != set(original):
            preserve.add(sid)
    return preserve


def validate(log, base, item):
    """Check the recorded conditions and return the ceiling decision."""
    if base["model"] is not None or item["model"] is None:
        raise ValueError("can only change one public phase")
    label, _ = adequacy.decision(log, base, item)
    proof = item["confirmation"]
    if label not in ("added", "rejected") or min(base["dev"], proof["old"]) <= adequacy.LIMIT:
        raise ValueError("public fit must fail both preliminary limits")
    outside = item["two_bands"]["confirmation"]
    if (
        not math.isfinite(outside)
        or outside > proof["outside"] + 1e-7
        or outside - proof["penalty"] <= 40
    ):
        raise ValueError("expected support outside two intervals")
    before = base["original"]
    model = item["model"]
    old, new = item["ablation"]["old"], item["ablation"]["new"]
    i = old["position"]
    if (
        "witness" in model
        or not 0 <= i < len(before)
        or list(model["parents"]) != before[:i] + before[i + 1 :]
    ):
        raise ValueError("changed public co-phases")
    values = [
        old["amplitude"],
        old["raw_dev"],
        old["delta"],
        old["outside"],
        new["delta"],
        new["outside"],
    ]
    if not all(math.isfinite(v) for v in values) or not ablation.supported(new):
        raise ValueError("invalid new-phase support")
    if len(before) == 1:
        if old["raw_dev"] <= 1.25 * 8501:
            raise ValueError("single-phase raw fit was adequate")
    elif ablation.supported(old) and old["amplitude"] > ablation.TINY:
        raise ValueError("old phase was supported")
    return label == "added"


def verify(old, fit, log, base, proposal, label, stats):
    """Recheck both windows after calculating phase-removal evidence."""
    remaining = bands.wide_check(old, fit, proposal["model"], proposal["confirmation"])
    if remaining is None:
        return base, stats
    item = dict(proposal, two_bands={"confirmation": remaining})
    under_limit = validate(log, base, item)
    if under_limit != (label == "added"):
        raise ValueError("inconsistent ceiling decision")
    stats["under_limit" if under_limit else "over_limit"] += 1
    stats["added"] += 1
    return item, stats
