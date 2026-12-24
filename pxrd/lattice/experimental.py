"""Prepare a public experimental cell index for local residual search."""

import argparse
import json
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pyarrow.parquet as pq

from pxrd.lattice.index import Builder
from pxrd.lattice.public import Z, basis
from pxrd.library import eligible, masks

TOKEN = re.compile(r"([A-Z][a-z]?)(\d*(?:\.\d+)?)")


def formula(value):
    numbers = Counter()
    for word in value.strip(" -").split():
        match = TOKEN.fullmatch(word)
        if not match or match[1] not in Z:
            return None
        atom, count = match.groups()
        n = float(count or "1")
        if not n.is_integer() or not 1 <= n <= 256:
            return None
        numbers[atom] += int(n)
    return numbers or None


def eligible_rows(data, allowed, counts):
    for i, record in enumerate(data):
        counts["read"] += 1
        atoms = formula(record["cellformula"])
        if not atoms:
            counts["unsupported_formula"] += 1
            continue
        if not eligible(allowed, atoms):
            counts["excluded_elements"] += 1
            continue
        size = sum(atoms.values())
        edge = [record[k] for k in ("a", "b", "c")]
        angles = [record[k] for k in ("alpha", "beta", "gamma")]
        if (
            not all(edge + angles)
            or not record["vol"]
            or size > 240
            or not 2.0 <= record["vol"] / size <= 120.0
            or min(edge) < 1
            or max(edge) > 55
            or min(angles) < 20
            or max(angles) > 160
        ):
            counts["outside_cell_bounds"] += 1
            continue
        z = tuple(sorted(Z[s] for s in atoms))
        metrics = np.r_[np.array(edge) * 1e-10, np.deg2rad(angles)]
        yield metrics, z, str(record["file"]), size, i


def build(metadata, inputs, root):
    if root.exists():
        raise FileExistsError(root)
    temporary = root.with_name(root.name + ".partial")
    builder = Builder(temporary)
    allowed = masks([x["elements"] for x in json.loads((inputs / "samples.json").read_bytes())])
    counts = Counter()
    chem = {}
    ids, groups, nsites, ordinal = [], [], [], []
    base = 0
    for batch in pq.ParquetFile(metadata).iter_batches(5000, use_threads=False):
        rows = list(eligible_rows(batch.to_pylist(), allowed, counts))
        if rows:
            metrics, z, names, sites, indices = zip(*rows)
            cells = basis(metrics)
            valid = np.isfinite(cells).all((1, 2)) & (np.diagonal(cells, axis1=1, axis2=2) > 0).all(
                1
            )
            counts["degenerate"] += int((~valid).sum())
            if valid.any():
                lines = builder.add(cells[valid])
                counts["no_lines"] += int((lines == 0).sum())
                for j in np.flatnonzero(valid):
                    ids.append(names[j])
                    groups.append(chem.setdefault(z[j], len(chem)))
                    nsites.append(sites[j])
                    ordinal.append(base + indices[j])
        base += batch.num_rows
    builder.close()
    counts["eligible"] = len(ids)
    if not len(ids) or not len(ids) == len(set(ids)) == builder.size:
        raise ValueError("inconsistent cell data")
    np.savez(
        temporary / "keys.npz",
        ids=np.array(ids, dtype="S"),
        groups=np.array(groups, dtype="i"),
        nsites=np.array(nsites, dtype="i"),
        ordinal=np.array(ordinal, dtype="i"),
    )
    (temporary / "chemistry.json").write_text(json.dumps(list(chem)))
    origin = {"begin": 0, "end": base, "stats": dict(counts)}
    (temporary / "origin.json").write_text(json.dumps(origin, indent=2))
    temporary.rename(root)
    print(origin, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("metadata", type=Path)
    p.add_argument("root", type=Path)
    p.add_argument("--inputs", type=Path, default=Path("pxrd-challenge/inputs"))
    a = p.parse_args()
    build(a.metadata, a.inputs, a.root)
