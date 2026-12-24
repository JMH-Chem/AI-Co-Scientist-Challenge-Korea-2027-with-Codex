"""Freeze a mixture of newly indexed CIFs and unchanged public co-phases."""

import argparse
import json
import re
from pathlib import Path

from pymatgen.core import Structure
from pymatgen.io.cif import CifWriter

from pxrd.library import connect, get_structure
from pxrd.prototypes.co_phases import validate as verify_parents
from pxrd.prototypes.complete import choose
from pxrd.refit.freeze import digest
from pxrd.refit.select import read


def merge(trials):
    """Return the candidate with the lowest deviance for one common input fit."""
    first = trials[0]
    if any(t["original"] != first["original"] or t["dev"] != first["dev"] for t in trials):
        raise ValueError("different baseline fits")
    return min(
        trials,
        key=lambda t: t["model"]["dev"] if t["model"] is not None else float("inf"),
    )


def combine(paths):
    groups = [read(path) for path in paths]
    if not groups or any(g.keys() != groups[0].keys() for g in groups):
        raise ValueError("unmatched indexed sets")
    return {sid: merge([row[sid] for row in groups]) for sid in groups[0]}


def selection(record, fraction, evidence=None):
    before = record["original"]
    if not 1 <= len(before) <= 4 or len(set(before)) != len(before) or min(before) < 0:
        raise ValueError("invalid original phase IDs")
    if not choose(record, fraction):
        return before, None
    item = record["model"]
    fixed = item["parents"]
    verify_parents(item, before, evidence)
    cif = Structure.from_str(item["cif"], fmt="cif")
    if not cif.is_ordered or set(cif.symbol_set) != set(item["elements"]):
        raise ValueError("invalid generated CIF")
    return fixed, item


def alternatives(records, fits, predictions, method):
    logs, picks = read(fits), read(predictions)
    if logs.keys() != records.keys() or picks.keys() != records.keys():
        raise ValueError("unmatched fallback alternatives")
    result = {}
    for sid, fit in records.items():
        n = len(fit["original"])
        row = picks[sid][method]
        if (
            fit["original"] != picks[sid]["original"]
            or len(row) != n
            or len(set(row)) != n
            or min(row) < 0
            or row not in logs[sid]["shortlist"][n - 1]
        ):
            raise ValueError("incompatible alternative or search record")
        result[sid] = row
    return result


def freeze(root, tag, files, records, fraction, fallback=None, evidence=None):
    if not re.fullmatch("[a-zA-Z0-9_-]+", tag):
        raise ValueError("invalid label")
    logs = read(evidence) if evidence else {}
    if evidence is not None:
        if logs.keys() != records.keys():
            raise ValueError("co-phase evidence and proposals disagree")
        files = [*files, evidence]
    folder = Path("runs") / tag
    hashes = Path("runs") / (tag + ".sha256")
    samples = json.loads((root / "samples.json").read_bytes())
    if {s["sample_id"] for s in samples} != records.keys() or len(samples) != len(records):
        raise ValueError("input ID mismatch")
    if hashes.exists() or folder.exists():
        raise FileExistsError(tag)
    (folder / "cifs").mkdir(parents=True)
    db = connect()
    predictions, existing = {}, {}
    new_count = 0
    try:
        for j, data in enumerate(samples):
            sid = data["sample_id"]
            rows, model = selection(records[sid], fraction, logs.get(sid))
            if model is None and fallback is not None:
                rows = fallback[sid]
            required = set(data["elements"])
            elements = set()
            names = []
            for row in rows:
                path = f"cifs/union_{row + 1}.cif"
                if row not in existing:
                    cell = get_structure(db, row + 1)
                    CifWriter(cell).write_file(folder / path)
                    existing[row] = cell.symbol_set
                names.append(path)
                elements.update(existing[row])
            if model is not None:
                elements.update(model["elements"])
                if elements != required:
                    raise ValueError("generated combination must explain every element")
                name = f"cifs/indexed_{j:06}.cif"
                (folder / name).write_text(model["cif"])
                names.append(name)
                new_count += 1
            if elements - required:
                raise ValueError("unexpected elements in public co-phases")
            predictions[sid] = names
    finally:
        db.close()
    path = folder / "predictions.json"
    path.write_text(json.dumps(predictions, indent=2))
    entries = [*files, path, *sorted((folder / "cifs").glob("*.cif"))]
    with hashes.open("x") as f:
        for item in entries:
            print(digest(item), item, sep="  ", file=f)
    print(tag, len(predictions), sum(map(len, predictions.values())), "indexed", new_count)
    print(hashes, len(entries), digest(hashes))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("proposals", type=Path, nargs="+")
    p.add_argument("--inputs", type=Path, default=Path("pxrd-challenge/inputs"))
    p.add_argument("--fraction", type=float, default=0.90)
    p.add_argument("--fallback", nargs=2, type=Path, metavar=("FITS", "PREDICTIONS"))
    p.add_argument("--evidence", type=Path)
    p.add_argument("--method", default="contrast_wls")
    group = p.add_mutually_exclusive_group(required=True)
    group.add_argument("--tag")
    group.add_argument("--combine", type=Path)
    args = p.parse_args()
    records = combine(args.proposals)
    if args.tag:
        extra = args.fallback or []
        other = alternatives(records, *extra, args.method) if extra else None
        freeze(
            args.inputs,
            args.tag,
            args.proposals + extra,
            records,
            args.fraction,
            other,
            args.evidence,
        )
    else:
        if args.fallback:
            p.error("--fallback requires freezing one submission with --tag")
        with args.combine.open("x") as f:
            for name, item in records.items():
                print(json.dumps([name, item], allow_nan=False, separators=(",", ":")), file=f)
