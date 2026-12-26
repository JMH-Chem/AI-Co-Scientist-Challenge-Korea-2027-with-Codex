"""Read the anonymous P1 prototype archive from Alexandria, never its helper script.

Data: Alexandria, https://alexandria.icams.rub.de/data/pbe/prototypes.tar.bz2
CC BY 4.0. Convert dummy species to site groups and remove the volume scale.
"""

import argparse
import bz2
import hashlib
import json
import math
import re
import tarfile
from collections import Counter, defaultdict
from pathlib import Path

import numpy as np
import spglib
from pymatgen.core import Lattice

from pxrd.prototypes.encyclopedia import family

SOURCE = "alexandria-prototypes"
EDITION = "cca31a777f3239a514a2e917f8237e37fe079afdcdcb89bea28694de4dc24d7c"
SIZE = 60_559_936
TOTAL = 223_791
ALL_AXIAL = {"axial": [TOTAL] * 4}
# Limits by arity. The number of assignments per motif grows factorially.
LIMITS = {
    "cubic": [100, 400, 550, 260],
    "axial": [120, 1200, 1400, 160],
    "ortho": [64, 500, 500, 48],
}
PATH = re.compile(r"prototypes/([1-8])/([A-I0-9]+)/\2_(\d+)_spg(\d+)[.]cif")
FIELDS = [
    "_atom_site_type_symbol",
    "_atom_site_label",
    "_atom_site_symmetry_multiplicity",
    "_atom_site_fract_x",
    "_atom_site_fract_y",
    "_atom_site_fract_z",
    "_atom_site_occupancy",
]


def anonymous(raw, arity):
    """Parse the fixed dummy-species format without creating actual elements."""
    fields = raw.decode("ascii").split()
    first = fields.index(FIELDS[0])
    if (
        fields[first : first + len(FIELDS)] != FIELDS
        or fields[fields.index("_symmetry_Int_Tables_number") + 1] != "1"
    ):
        raise ValueError("expected P1 and complete site table")
    entries = fields[first + len(FIELDS) :]
    if not entries or len(entries) % len(FIELDS):
        raise ValueError("empty or truncated site table")
    xyz, labels = [], []
    for j in range(0, len(entries), len(FIELDS)):
        symbol, _, mult, x, y, z, occ = entries[j : j + len(FIELDS)]
        code = re.fullmatch(r"Xx([a-d])(?:0\+)?", symbol)
        if not code or mult != "1" or float(occ) != 1.0:
            raise ValueError("expected full anonymous sites")
        labels.append(ord(code[1]) - ord("a") + 1)
        xyz.append((float(x), float(y), float(z)))
    if set(labels) != set(range(1, arity + 1)) or not np.isfinite(xyz).all():
        raise ValueError("invalid anonymous groups")
    keys = ["length_a", "length_b", "length_c", "angle_alpha", "angle_beta", "angle_gamma"]
    params = [float(fields[fields.index("_cell_" + key) + 1]) for key in keys]
    if not np.isfinite(params).all() or min(params) <= 0 or max(params[3:]) >= 180:
        raise ValueError("invalid lattice")
    cell = Lattice.from_parameters(*params).matrix
    declared = float(fields[fields.index("_cell_volume") + 1])
    if not np.isclose(np.linalg.det(cell), declared, rtol=2e-5) or declared <= 0:
        raise ValueError("inconsistent cell volume")
    return cell, np.asarray(xyz) % 1, np.asarray(labels, dtype=int)


def reduced(labels):
    counts = Counter(labels).values()
    return sorted(int(n // math.gcd(*counts)) for n in counts)


def describe(raw, arity, stoich, sg):
    cell, xyz, labels = anonymous(raw, arity)
    if reduced(labels) != sorted(stoich):
        return "composition"
    if len(xyz) > 48 or not 1.0 < np.linalg.det(cell) / len(xyz) < 200:
        return "size"
    group = spglib.get_symmetry_dataset((cell, xyz, labels), symprec=0.01)
    if group is None or group.number != sg:
        return "symmetry"
    sites = group.std_types
    if len(sites) > 48 or reduced(sites) != sorted(stoich):
        return "standard"
    a = group.std_lattice
    f = group.std_positions % 1
    volume = float(np.linalg.det(a))
    if not 1 < volume / len(sites) < 200 or not np.isfinite(f).all():
        return "geometry"
    if len(f) > 1:
        distance = Lattice(a).get_all_distances(f, f)
        np.fill_diagonal(distance, np.inf)
        if np.min(distance) < 0.5:
            return "geometry"
    # Characterise each element by its occupied Wyckoff orbits, not by
    # the input cell's choice of axes, size or order of dummy symbols.
    by_type = defaultdict(list)
    for i in np.unique(group.equivalent_atoms):
        by_type[int(labels[i])].append(group.wyckoffs[i])
    key = (sg, len(sites), tuple(sorted("".join(sorted(v)) for v in by_type.values())))
    metric = a / volume ** (1 / 3)
    model = dict(
        family="triclinic" if sg in (1, 2) else family(sg),
        cell=metric.tolist(),
        frac=f.tolist(),
        sites=(sites - 1).tolist(),
    )
    # Shape statistic for the most central member within a key.
    lengths = np.linalg.norm(metric, axis=1)
    return key, np.log(lengths), model


def select(groups, limits=LIMITS):
    buckets = defaultdict(list)
    for key, entries in groups.items():
        sg, _, letters = key
        buckets[family(sg), len(letters)].append(key)
    models = []
    for (kind, arity), keys in sorted(buckets.items()):
        # Prefer recurring geometries, then smaller conventional cells.
        keys.sort(key=lambda k: (-len(groups[k]), k[1], k))
        for key in keys[: limits[kind][arity - 1]]:
            items = groups[key]
            points = np.stack([vector for _, vector, _ in items])
            distance = np.linalg.norm(points - np.median(points, axis=0), axis=1)
            best = min(range(len(items)), key=lambda i: (distance[i], items[i][0]))
            name, _, model = items[best]
            models.append(dict(model, identifier="alex-" + Path(name).stem))
    return models


def collect(path, *, axial=False, monoclinic=False, triclinic=False):
    if sum((axial, monoclinic, triclinic)) > 1:
        raise ValueError("choose a single symmetry scope")
    minimum, maximum = (1, 2) if triclinic else (3, 15) if monoclinic else (16, 230)
    with path.open("rb") as src:
        if path.stat().st_size != SIZE or hashlib.file_digest(src, "sha256").hexdigest() != EDITION:
            raise ValueError("expected the pinned archive of anonymous Alexandria prototypes")
    types, omitted = defaultdict(list), Counter()
    total = 0
    with bz2.open(path, "rb") as data, tarfile.open(fileobj=data, mode="r|") as archive:
        for member in archive:
            archive.members.clear()
            if not member.isfile() or not member.name.endswith(".cif"):
                continue
            total += 1
            if total % 20000 == 0:
                print(total, len(types), flush=True)
            match = PATH.fullmatch(member.name)
            if match is None:
                raise ValueError("unexpected CIF name")
            arity, sg = int(match[1]), int(match[4])
            stoich = [int(v or 1) for v in re.findall(r"[A-I]([0-9]*)", match[2])]
            if arity != len(stoich):
                omitted["name_arity"] += 1
                continue
            if (
                arity > 4
                or not minimum <= sg <= maximum
                or sum(stoich) > 24
                or (axial and not 75 <= sg <= 194)
            ):
                omitted["scope"] += 1
                continue
            if not 0 < member.size < 1_000_000:
                raise ValueError("invalid member length")
            raw = archive.extractfile(member).read()
            try:
                parsed = describe(raw, arity, stoich, sg)
            except (ValueError, IndexError, UnicodeError):
                parsed = "format"
            if isinstance(parsed, str):
                omitted[parsed] += 1
            else:
                key, point, model = parsed
                types[key].append((member.name, point, model))
    if total != TOTAL or total != sum(omitted.values()) + sum(map(len, types.values())):
        raise ValueError("incomplete archive")
    return types, total, omitted


def extract(path, output, *, axial=False):
    types, total, omitted = collect(path, axial=axial)
    limits = ALL_AXIAL if axial else LIMITS
    models = select(types, limits)
    if not models or len({v["identifier"] for v in models}) != len(models):
        raise ValueError("empty or repeated model identifiers")
    counts = Counter(m["family"] + str(len(set(m["sites"]))) for m in models)
    summary = dict(
        source=SOURCE,
        edition=EDITION,
        limits=limits,
        total=total,
        excluded=omitted,
        groups=len(types),
        eligible=len(models),
        counts=counts,
    )
    body = json.dumps(dict(summary=summary, models=models), allow_nan=False, separators=(",", ":"))
    with output.open("x") as f:
        f.write(body)
    print(summary, hashlib.sha256(body.encode()).hexdigest())


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("archive", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--axial", action="store_true", help="keep all accepted groups in SG 75–194")
    args = p.parse_args()
    extract(args.archive, args.output, axial=args.axial)
