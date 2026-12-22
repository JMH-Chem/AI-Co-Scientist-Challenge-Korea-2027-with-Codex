"""Unofficial per-phase recall for predictions with incorrect or missing phase counts."""

import argparse
import itertools
import json
from collections import Counter
from functools import lru_cache
from pathlib import Path

import numpy as np
from pymatgen.analysis.structure_matcher import StructureMatcher
from pymatgen.core import Structure

from pxrd.coverage import formula
from pxrd.library import connect
from pxrd.report import METHODS, read


def max_matches(matrix):
    """Largest one-to-one matching, permitting unmatched rows and columns."""
    if not matrix or not matrix[0]:
        return 0
    if len(matrix) > len(matrix[0]):
        matrix = list(zip(*matrix))
    return max(
        sum(row[j] for row, j in zip(matrix, order))
        for order in itertools.permutations(range(len(matrix[0])), len(matrix))
    )


def evaluate(methods):
    root = Path("pxrd-challenge/reference")
    targets = read(root / "target.json")
    runs = {m: read(f"runs/{m}/predictions.json") for m in methods}
    results = {m: read(m + "-results.json")["samples"] for m in methods}
    stats = {m: {k: Counter() for k in range(1, 5)} for m in methods}
    db = connect()
    matcher = StructureMatcher(ltol=0.2, stol=0.3, angle_tol=5)

    @lru_cache(maxsize=None)
    def pred_formula(path):
        key = int(Path(path).stem.removeprefix("mp500_"))
        (numbers,) = db.execute("select numbers from systems where id=?", (key,)).fetchone()
        return formula(np.frombuffer(numbers, "<i4"))

    @lru_cache(maxsize=1000)
    def parse(data):
        return Structure.from_str(data, fmt="cif")

    for sid, paths in targets.items():
        references = [Structure.from_file(root / path) for path in paths]
        ref_formulas = [formula(s.atomic_numbers) for s in references]

        @lru_cache(maxsize=None)
        def match(i, data, references=references):
            try:
                return matcher.fit(references[i], parse(data))
            except (ValueError, ArithmeticError, RuntimeError):
                return False

        k = len(paths)
        for name in methods:
            files = runs[name].get(sid, [])
            matrix = [
                [
                    ref == pred_formula(p) and match(i, (Path("runs") / name / p).read_text())
                    for p in files
                ]
                for i, ref in enumerate(ref_formulas)
            ]
            correct = int(max_matches(matrix))
            assert (correct == k == len(files)) == results[name][sid]
            group = stats[name][k]
            group["matched"] += correct
            group["phases"] += k
            group["predicted"] += len(files)
            group["any_hit"] += int(correct > 0)
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("names", nargs="*")
    evaluate(parser.parse_args().names or METHODS)
