"""Input-only trace of an already frozen synthetic OVERLAP run.

No label reader or hidden-row list is needed. Trace every observation, hash
all replayed decisions in order, and refuse to certify a different replay.
"""

import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np

from pxrd.prototypes import (
    adequacy,
    cells,
    confirm,
    joint,
    ortho,
    overlap,
    reconsider,
    variants,
    window,
)
from pxrd.prototypes.priority import validate_decisions
from pxrd.refit import run
from pxrd.refit.flexible import prior
from pxrd.refit.lineup import digest
from pxrd.refit.select import read
from pxrd.refit.spectral import Instrument, Spectrum

INPUTS = Path("split/tune")
SOURCE = "variants-tune-miss/final.jsonl"
FIT = "tune-metric-miss.jsonl"
OUTPUT = "b0f81885a3a6059313c2881a3ed1a8bdee0b423d7527c50cbdbaa40f04e412f5"
PINNED = {
    SOURCE: "a57d3bcaca431f5b8a53fcac4fd566d9f59fffc67abb88ded5316d76bf0bcfea",
    FIT: "c89edaff51cf87971c579024cbc8d9ca1a4d81ebaa5e44a814412571f044f9c2",
    "split/tune/samples.json": "c953daf154d79638212fff98877fa9a0c4aff99a91788fb4f5b8ea5edd5fd2e6",
    "split/tune/profiles.npz": "6244d5f52c0335ed48e5838868d67adb26e43ae5fe242826d7755c9eb008f898",
    "variants.json": "55336bd6aab14564f30d03e599cf5936c1c96d1dd167bee9a875b726a563c9f3",
    **cells.OTHER,
    **variants.CENTRES,
}


def pack(model, cell):
    """Store unrounded coordinates so early comparisons do not depend on CIF precision."""
    if not model.plausible(cell):
        return None
    return [
        np.asarray(model.z)[model.motif.sites].tolist(),
        model.motif.frac.tolist(),
        np.asarray(cell).tolist(),
    ]


class Capture:
    def __init__(self, family, trace):
        self.engine = family.proposals
        self.library = family.library
        self.trace = trace

    def proposals(self, co, elements, bank):
        broad = self.engine(co, elements, bank, limit=overlap.BROAD)
        narrow = overlap.shortlist(co, broad)
        for key, group in (("broad", broad), ("narrow", narrow)):
            self.trace[key].extend(v for m, c in group if (v := pack(m, c)) is not None)
        return narrow


def trace_sample(y, db, log, elements, base, families):
    validate_decisions(log, base)
    if not reconsider.inadequate(base):
        return base, None
    model = base["model"]
    parents, support = tuple(model["parents"]), frozenset(model["elements"])
    if not support <= elements or not 1 <= len(support) <= 4:
        raise ValueError("unexpected generated element support")
    old = confirm.setup(y, db)
    fit = confirm.indexed(old, model)
    if not fit.active or fit.dev + prior(fit.shape) <= adequacy.LIMIT:
        return base, None
    scan = Spectrum(y, db)
    shape = Instrument(fit.shape.split, fit.shape.width, fit.shape.eta, fit.shape.alpha)
    level = log["levels"][len(base["original"]) - 1]
    public = dict(original=base["original"], dev=base["dev"], model=None, trials=base["trials"])
    trace = dict(broad=[], narrow=[], fitted=[], finalists=[])

    def trials():
        for family in families:
            source = Capture(family, trace)
            for choice, option, cell in joint.profiles(scan, parents, shape, support, source):
                if (packed := pack(option, cell)) is None:
                    raise ValueError("retained unphysical cell")
                trace["fitted"].append(packed)
                yield choice, option, cell, parents, model.get("witness")

    finalists = list(joint.challengers(trials(), public))
    if not finalists:
        return base, trace
    trace["finalists"] = [entry["model"]["cif"] for entry in finalists]
    proposal, _ = window.propose(y, db, level, public, finalists, protect_window=True)
    label, _ = adequacy.decision(log, public, proposal)
    if label == "public":
        return base, trace
    if label not in ("added", "rejected"):
        raise ValueError("unexpected public comparison")
    new = proposal["model"]
    joint.assert_same_support(model, new)
    # Also measure the comparison that the absolute gate would normally skip.
    replacement = window.evidence(old, confirm.setup(y, db), fit, new)
    accepted = label == "added" and replacement is not None
    trace.update(
        winner=new["cif"],
        absolute=label == "added",
        relative=replacement is not None,
        accepted=accepted,
    )
    return (dict(proposal, replacement=replacement) if accepted else base), trace


def line(*entries):
    return (json.dumps(entries, allow_nan=False, separators=(",", ":")) + "\n").encode()


def main(output):
    if any(digest(Path(f)) != pin for f, pin in PINNED.items()):
        raise ValueError("unexpected inputs to the synthetic trace")
    ids, elements, profiles = run.read(INPUTS)
    fits, baseline = read(Path(FIT)), read(Path(SOURCE))
    if len(ids) != 1200 or list(baseline) != ids or set(ids) != fits.keys():
        raise ValueError("unexpected sample alignment")
    cells.initialize(Path("axis-templates.json"))
    ortho.initialize(Path("alex.json"))
    families = (cells, ortho, *variants.libraries(Path("variants.json")))
    run.startup()
    replay = hashlib.sha256()
    counts = Counter()
    with (
        output.open("xb") as raw,
        gzip.GzipFile(filename="", fileobj=raw, mode="wb", mtime=0, compresslevel=2) as stream,
    ):
        for i, (sid, group, y) in enumerate(zip(ids, elements, profiles, strict=True), 1):
            selected, trace = trace_sample(y, run.db, fits[sid], group, baseline[sid], families)
            replay.update(line(sid, selected))
            stream.write(line(sid, trace))
            if trace is not None:
                counts["active"] += 1
                counts["changed"] += int(trace.get("accepted", False))
            if i % 100 == 0:
                print(i, dict(counts), flush=True)
        if replay.hexdigest() != OUTPUT or counts != {"active": 145, "changed": 1}:
            raise ValueError("not the preregistered replay")
        stream.write(line("verified", OUTPUT))
    print("verified", OUTPUT)
    print("trace", digest(output))


if __name__ == "__main__":
    main(Path("overlap-selection-trace.jsonl.gz"))
