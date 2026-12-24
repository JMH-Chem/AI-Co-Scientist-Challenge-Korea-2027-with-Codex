"""Turn public AFLOW relaxation metadata into a lattice-only candidate bank."""

import argparse
import hashlib
import json
from collections import Counter
from pathlib import Path

import numpy as np
import orjson

from pxrd.expand.nomad import read
from pxrd.library import SYMBOL, eligible, masks

Z = {symbol: i for i, symbol in enumerate(SYMBOL)}
COLUMNS = ("a", "b", "c", "alpha", "beta", "gamma")


def basis(metrics):
    """SI lengths and radian cell angles to row vectors in angstrom."""
    a, b, c, alpha, beta, gamma = np.asarray(metrics, float).T
    a, b, c = (v * 1e10 for v in (a, b, c))
    cells = np.zeros((len(a), 3, 3), float)
    cells[:, 0, 0] = a
    cells[:, 1, 0] = b * np.cos(gamma)
    cells[:, 1, 1] = b * np.sin(gamma)
    cells[:, 2, 0] = c * np.cos(beta)
    with np.errstate(divide="ignore", invalid="ignore"):
        cells[:, 2, 1] = c * (np.cos(alpha) - np.cos(beta) * np.cos(gamma)) / np.sin(gamma)
        cells[:, 2, 2] = np.sqrt(c * c - cells[:, 2, 0] ** 2 - cells[:, 2, 1] ** 2)
    return cells


def parse(record, allowed, stats):
    stats["records"] += 1
    file = record.get("mainfile", "")
    if file.split("/")[-1].split(".")[:3] != ["vasprun", "xml", "relax2"]:
        stats["other_stage"] += 1
        return None
    stats["relax2"] += 1
    try:
        results = record["results"]
        elements = frozenset(results["material"]["elements_exclusive"].split())
        n = record["optimade"]["nsites"]
        info = results["properties"]["structures"]["structure_original"]["lattice_parameters"]
        metrics = tuple(float(info[c]) for c in COLUMNS)
        chem = tuple(sorted(Z[v] for v in elements))
        if not elements or not n or min(metrics) <= 0 or not np.isfinite(metrics).all():
            raise ValueError("invalid cell metadata")
    except (ValueError, TypeError, KeyError):
        stats["unsupported"] += 1
        return None
    if not eligible(allowed, elements):
        stats["ineligible"] += 1
        return None
    return metrics, chem, record["entry_id"], int(n)


def convert(meta, folder, inputs, begin, end):
    from pxrd.lattice.index import Builder

    allowed = masks([v["elements"] for v in orjson.loads((inputs / "samples.json").read_bytes())])
    if not 0 <= begin < end or not (meta / f"meta-{end - 1:05}.json.gz").exists():
        raise ValueError("missing required pages")
    if folder.exists():
        raise FileExistsError(folder)
    temp = folder.with_name(folder.name + ".partial")
    builder = Builder(temp)
    stats = Counter()
    lookup = {}
    groups, ids, nsites = [], [], []
    digest = hashlib.sha256()
    for i in range(begin, end):
        page = read(meta / f"meta-{i:05}.json.gz")
        digest.update(orjson.dumps(page, option=orjson.OPT_SORT_KEYS))
        rows = [item for rec in page["data"] if (item := parse(rec, allowed, stats)) is not None]
        if not rows:
            continue
        metrics, chem, keys, sizes = zip(*rows)
        cells = basis(metrics)
        valid = np.isfinite(cells).all((1, 2)) & (np.diagonal(cells, axis1=1, axis2=2) > 0).all(1)
        if not valid.all():
            stats["degenerate"] += int((~valid).sum())
        lengths = builder.add(cells[valid])
        stats["no_lines"] += int((lengths == 0).sum())
        for j in np.flatnonzero(valid):
            groups.append(lookup.setdefault(chem[j], len(lookup)))
            ids.append(keys[j])
            nsites.append(sizes[j])
    if not len(ids) or len(ids) != len(set(ids)) or len(ids) != builder.size:
        raise ValueError("index and key mismatch")
    builder.close()
    stats["eligible"] = len(ids)
    np.savez(
        temp / "keys.npz",
        groups=np.array(groups, "i"),
        ids=np.array(ids, dtype="S"),
        nsites=np.array(nsites, "i"),
    )
    (temp / "chemistry.json").write_text(json.dumps(list(lookup)))
    data = {"begin": begin, "end": end, "sha256": digest.hexdigest(), "stats": dict(stats)}
    (temp / "origin.json").write_text(json.dumps(data, indent=2))
    temp.rename(folder)
    print(data, flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("metadata", type=Path)
    p.add_argument("folder", type=Path)
    p.add_argument("begin", type=int)
    p.add_argument("end", type=int)
    p.add_argument("--inputs", type=Path, default=Path("pxrd-challenge/inputs"))
    a = p.parse_args()
    convert(a.metadata, a.folder, a.inputs, a.begin, a.end)
