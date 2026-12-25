"""Sealed, aggregate-only site reach for the original one-hidden tuning draw."""

import argparse
import hashlib
import json
from collections import Counter
from contextlib import closing
from pathlib import Path

from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.expand import audit
from pxrd.library import connect
from pxrd.prototypes import color, occupation, wyckoff
from pxrd.prototypes.metric_reach import PINNED, SOURCE, TRUTH
from pxrd.prototypes.orbit_diagnostic import ratio
from pxrd.prototypes.reconsider import inadequate
from pxrd.refit import evaluate
from pxrd.refit.lineup import digest
from pxrd.refit.withhold import omit

ELEMENTS = "split/tune/samples.json"
INPUTS = {"expanded.db": wyckoff.DB, SOURCE: PINNED[SOURCE], ELEMENTS: PINNED[ELEMENTS]}
SIZE = 1200


def checked(inputs):
    for name, pin in inputs.items():
        if digest(Path(name)) != pin:
            raise ValueError("unexpected tuning set")


def reach(stats, prefix, choices):
    values = sorted(choices)
    if set(values) - set(occupation.METHODS):
        raise ValueError("unknown operation")
    for name in values:
        stats[prefix + "_" + name] += 1
        if "single" not in values:
            stats[prefix + "_new_" + name] += 1
    stats[prefix + "_combination_" + ("+".join(values) or "none")] += 1


def missing_phase(target, hidden, record, atom, stats):
    """Select a target only for post-seal analysis of conditional reach."""
    parents = tuple(record["model"]["parents"])
    if hidden not in target or hidden in record["original"] or hidden in parents:
        raise ValueError("one omitted target required")
    others = [row for row in target if row != hidden]
    if len(others) != len(parents):
        return None
    stats["same_depth"] += 1
    if others and not evaluate.equivalent(others)(parents):
        return None
    stats["parents"] += 1
    ref = audit.parse(hidden + 1)
    if audit.matcher.fit(ref, atom):
        stats["matched"] += 1
        return None
    stats["missed"] += 1
    return ref


def measure_stream(trials, sha, expected, stats):
    ratios, matched = set(), set()
    goal = ratio(expected.atomic_numbers) if expected is not None else None
    for method, cell, model in trials:
        stats["tried_" + method] += 1
        sha.update(method.encode("ascii") + bytes([len(model.numbers)]))
        for data in model.vectors(cell):
            sha.update(data)
        if goal is None or method in matched or ratio(model.numbers) != goal:
            continue
        ratios.add(method)
        atom = Structure(cell, model.numbers.tolist(), model.frac)
        trial = Structure.from_str(str(CifWriter(atom)), fmt="cif")
        if audit.matcher.fit(expected, trial):
            matched.add(method)
    if goal is not None:
        reach(stats, "ratio", ratios)
        reach(stats, "cif", matched)


def analyze(db, validation=None):
    """The stream digest covers every feasible guess, including later unused ones."""
    samples = json.loads(Path(ELEMENTS).read_bytes())
    names = [f"tune-{i:05}" for i in range(SIZE)]
    records = evaluate.records(Path(SOURCE), names)
    if [s["sample_id"] for s in samples] != names:
        raise ValueError("changed input order")
    groups = {k: Counter() for k in ("all", "high", "remaining")}
    sha = hashlib.sha256()
    for i, (sid, sample) in enumerate(zip(names, samples, strict=True)):
        record = records[sid]
        model = record["model"]
        sha.update(b"sample" + i.to_bytes(4, "little"))
        if model is None:
            continue
        atom = Structure.from_str(model["cif"], fmt="cif")
        if set(atom.symbol_set) != set(model["elements"]):
            raise ValueError("invalid generated phase")
        elements, fixed = color.observed(db, sample["elements"], model["parents"])
        stats = Counter(generated=1)
        expected = None
        if validation is not None:
            expected = missing_phase(*validation[i], record, atom, stats)
        trials = occupation.generate(atom, elements, fixed)
        measure_stream(trials, sha, expected, stats)
        groups["high" if inadequate(record) else "remaining"].update(stats)
        groups["all"].update(stats)
    if groups["all"]["generated"] != 575 or groups["high"]["generated"] != 155:
        raise ValueError("changed reference prediction counts")
    return dict(forecast=INPUTS[SOURCE], candidates=sha.hexdigest(), groups=groups)


def verify(seal, result):
    if set(seal) != set(result) or seal["candidates"] != result["candidates"]:
        raise ValueError("candidate digest changed during scoring")
    if seal["forecast"] != INPUTS[SOURCE] or set(seal["groups"]) != set(result["groups"]):
        raise ValueError("unexpected prediction")
    for k, block in result["groups"].items():
        counts = {i: n for i, n in block.items() if i.startswith("tried_") or i == "generated"}
        if counts != seal["groups"][k]:
            raise ValueError("candidate counts changed during scoring")


def main(seal, pin):
    checked(INPUTS)
    if seal is None:
        with closing(connect()) as db:
            return analyze(db)
    raw = Path(seal).read_bytes()
    if hashlib.sha256(raw).hexdigest() != pin:
        raise ValueError("unregistered candidate seal")
    original = json.loads(raw)
    checked({TRUTH: PINNED[TRUTH]})
    cases = json.loads(Path(TRUTH).read_bytes())
    if len(cases) != SIZE:
        raise ValueError("incorrect tuning size")
    validation = list(zip(cases, omit(cases), strict=True))
    audit.setup()
    evaluate.formula.cache_clear()
    audit.parse.cache_clear()
    try:
        result = analyze(audit.db, validation)
    finally:
        audit.db.close()
        evaluate.formula.cache_clear()
        audit.parse.cache_clear()
    verify(original, result)
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    method = p.add_mutually_exclusive_group(required=True)
    method.add_argument("--seal", action="store_true")
    method.add_argument("--score", nargs=2, metavar=("FILE", "DIGEST"))
    args = p.parse_args()
    print(json.dumps(main(*(args.score or (None, None))), indent=2, sort_keys=True))
