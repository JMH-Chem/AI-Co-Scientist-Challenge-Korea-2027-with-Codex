"""Stage only complete, ordered COD geometries with the declared unit-cell composition."""

import hashlib
import json
import re
from collections import Counter

import numpy as np
from pymatgen.core import Structure

from pxrd.expand.cod import REVISION
from pxrd.lattice.experimental import formula
from pxrd.library import SYMBOL


def decode(key, record, counts):
    if record is None:
        counts["incomplete"] += 1
        return None
    if record["file"] != key:
        raise ValueError("changed COD ID")
    formula_units = formula(record["cellformula"])
    if not formula_units:
        raise ValueError("expected an integer composition")
    try:
        s = Structure.from_str(record["cif_text"], fmt="cif", primitive=False)
    except (ValueError, KeyError, TypeError, IndexError, ArithmeticError, RuntimeError):
        counts["unparsed"] += 1
        return None
    if not s.is_ordered:
        counts["disorder"] += 1
        return None
    sites = [int(i) for i in s.atomic_numbers]
    if Counter(SYMBOL[z] for z in sites) != formula_units:
        counts["different_cell"] += 1
        return None
    if (
        s.volume / len(s) < 2
        or not np.isfinite(s.volume)
        or (len(s) > 1 and s.distance_matrix[np.triu_indices(len(s), 1)].min() < 0.55)
    ):
        counts["invalid_geometry"] += 1
        return None
    return key, sites, s.frac_coords, s.lattice.matrix, False


def ordered(cache, counts):
    meta = json.loads((cache / "metadata.json").read_bytes())
    labels = meta["labels"]
    if len(labels) != len(set(labels)) or not labels or meta["revision"] != REVISION:
        raise ValueError("unexpected COD selection")
    digest = hashlib.sha256()
    for key in labels:
        if not re.fullmatch(r"\d{7}", key):
            raise ValueError("invalid COD key")
        raw = (cache / (key + ".json")).read_bytes()
        digest.update(key.encode() + raw)
        counts["surveyed"] += 1
        row = decode(key, json.loads(raw), counts)
        if row is not None:
            yield row
    if digest.hexdigest() != meta["sha256"]:
        raise ValueError("changed COD archive")
