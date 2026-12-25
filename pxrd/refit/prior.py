"""Compare a frozen prediction with every earlier export, including legacy runs.

Read the registry only to locate prediction paths. Do not open score JSONs,
references, per-case outcomes, or any target files. Preserve aggregate counts.
"""

import argparse
import re
from pathlib import Path

from pxrd.refit.changes import compare, signatures
from pxrd.refit.lineup import check, digest
from pxrd.refit.report import TOTAL


def locations(root, registry, frozen):
    if digest(registry) != frozen:
        raise ValueError("registry changed")
    seen = set()
    for line in registry.read_text(encoding="utf-8").splitlines():
        checksum, name, _ = line.split("\t")
        if not re.fullmatch("[a-f0-9]{64}", checksum) or not re.fullmatch(
            r"(?:[a-z0-9_-]+/)*[a-z0-9_-]+-results\.json", name
        ):
            raise ValueError("invalid prior")
        entry = Path(name)
        directory = root / entry.parent / "runs" / entry.name.removesuffix("-results.json")
        if directory.resolve() != directory.absolute() or directory in seen:
            raise ValueError("repeated or linked prior folder")
        seen.add(directory)
        yield directory
    if not seen:
        raise ValueError("empty registry")


def differences(root, registry, frozen, bank, candidate, pinned):
    label = root / bank
    if (
        not re.fullmatch("[a-z]+db", bank)
        or not re.fullmatch("[a-z0-9_]+", candidate)
        or label.resolve() != label.absolute()
        or check(label, candidate, candidate) != pinned
    ):
        raise ValueError("unverified candidate")
    folder = label / "runs" / candidate
    now = signatures(folder)
    if len(now) != TOTAL:
        raise ValueError("incomplete candidate")
    rows = []
    for prior in locations(root, registry, frozen):
        if prior == folder:
            raise ValueError("candidate is already registered")
        rows.append(compare(signatures(prior), now))
    if digest(registry) != frozen or digest(label / "runs" / f"{candidate}.sha256") != pinned:
        raise ValueError("input changed during comparison")
    return rows


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("registry", type=Path)
    parser.add_argument("frozen")
    parser.add_argument("bank")
    parser.add_argument("candidate")
    parser.add_argument("pinned")
    a = parser.parse_args()
    data = differences(Path.cwd(), a.registry, a.frozen, a.bank, a.candidate, a.pinned)
    print("row\ttotal\tchanged\tcount_changed\tfixed_count_changed")
    for i, record in enumerate(data, 1):
        print(
            i,
            record["total"],
            record["changed"],
            record["count_changed"],
            record["fixed_count_changed"],
            sep="\t",
        )
