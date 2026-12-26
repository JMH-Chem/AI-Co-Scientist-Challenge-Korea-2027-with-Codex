"""Redraw anonymous median examples, or compare frozen diagnostics in aggregate."""

import argparse
import json
from collections import Counter
from pathlib import Path

import numpy as np

from pxrd.refit import curves
from pxrd.refit.lineup import digest
from pxrd.refit.report import TOTAL, read, score

# Pair the frozen ZIP with the hash of its independently reproduced official decisions.
SCORED = {
    "56e2ba775d350c06238bdd3674e4c4b9586485453f1a70fdd061fa18fd78c859": "358ee5088ac9378e9f96e7d841fad03de05f6bf2db901bcf7f0a9bdecb4b53ed",
    "18b8e6d6340b7d9f9284a2b89e2e31da2ce63b267a8d7e475432c2480a3ad50b": "6e3f13cc95b7a6a8f929fc1214008a3fa4acbb624b7a2bbb17e9e2ca9fed327a",
}


def validate(file, expected):
    if digest(file) != expected:
        raise ValueError("unexpected per-case diagnostic digest")
    data = read(file)
    ids, rows = data["ids"], data["records"]
    if (
        data["inputs"] != curves.INPUTS
        or len(ids) != TOTAL
        or len(set(ids)) != TOTAL
        or len(rows) != TOTAL
        or data["examples"] != curves.examples(rows)
    ):
        raise ValueError("unexpected diagnostic input, length, or example selection")
    return data


def groups(row):
    """Parallel comparisons. The separate groups need not be disjoint."""
    yield "all"
    yield "generated" if row["generated"] else "public"
    yield "covered" if row["covered"] else "incomplete"
    yield "active" if row["active"] else "inactive"
    yield "split" if row["response"]["split"] else "single_line"
    high = row["scaled"] > 1.25
    yield "poor" if high else "acceptable"
    if row["depth"] == 1:
        yield "single"
        return
    yield "multi"
    faint = row["relative"] < 0.1
    yield "faint" if faint else "stronger"
    weak = row["drops"][row["weak"]]
    low = weak["delta"] < 300
    local = weak["outside"] < 120
    yield "low" if low else "supported"
    yield "local" if local else "distributed"
    yield ("low" if low else "supported") + ("-local" if local else "-distributed")


def aggregate(data, correct=None):
    result = {}
    for sid, row in zip(data["ids"], data["records"], strict=True):
        for key in groups(row):
            item = result.setdefault(key, Counter())
            item["n"] += 1
            if correct is not None:
                item["errors"] += int(sid not in correct)
    return result


def compare(data, file, expected):
    if SCORED.get(data["archive"]) != expected or digest(file) != expected:
        raise ValueError("unexpected official digest")
    record = read(file)
    _, correct = score(record)
    if set(record["samples"]) != set(data["ids"]):
        raise ValueError("unmatched official outcomes")
    return aggregate(data, correct)


def figures(data, inputs, archive, output):
    ids, jobs = curves.load(inputs, archive, data["archive"])
    if ids != data["ids"]:
        raise ValueError("mismatched profile IDs")
    curves.init()
    rows = data["records"]
    sizes = Counter(map(curves.strata, rows))
    draws = []
    for key, i in data["examples"].items():
        row, labels, series = curves.fit_submission(jobs[i], detail=True)
        if row != rows[i] or curves.strata(row) != key:
            raise ValueError("cannot reconstruct the frozen curve")
        draws.append(
            dict(
                group=key,
                n=sizes[key],
                summary=row,
                labels=labels,
                curves=np.round(series, 7).tolist(),
            )
        )
    # No ID, file name, official outcome or reference label in the plot.
    body = json.dumps(
        dict(archive=data["archive"], total=len(rows), examples=draws),
        ensure_ascii=False,
        allow_nan=False,
        separators=(",", ":"),
    ).replace("<", r"\u003c")
    template = Path(__file__).with_name("curves.html").read_text(encoding="utf-8")
    if template.count("__OBSERVATIONS__") != 1:
        raise ValueError("expected one data marker")
    with output.open("x", encoding="utf-8") as out:
        out.write(template.replace("__OBSERVATIONS__", body))
    return {"examples": len(draws), "total": sum(sizes.values()), "sha256": digest(output)}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("file", type=Path)
    p.add_argument("expected")
    action = p.add_mutually_exclusive_group(required=True)
    action.add_argument("--figures", type=Path, nargs=3, metavar=("INPUTS", "ZIP", "HTML"))
    action.add_argument("--compare", nargs=2, metavar=("OFFICIAL", "OFFICIAL_SHA"))
    action.add_argument("--summary", action="store_true")
    args = p.parse_args()
    data = validate(args.file, args.expected)
    if args.figures:
        result = figures(data, *args.figures)
    elif args.compare:
        result = compare(data, Path(args.compare[0]), args.compare[1])
    else:
        result = aggregate(data)
    print(json.dumps(result, indent=2))
