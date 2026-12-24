"""Read only the pinned GNoME research release, without extracting ZIP paths.

Dataset: Merchant et al., Nature (2023), doi:10.1038/s41586-023-06735-9.
Data are CC BY-NC 4.0. This opt-in, standalone shard is not part of the
bulk catalogue, the primary predictions or the distributed software.
"""

import json
import re
import zipfile
from pathlib import Path

import numpy as np
from pymatgen.core import Lattice

from pxrd.expand.download import ROOT, download
from pxrd.library import SYMBOL

NUMBERS = {s: i for i, s in enumerate(SYMBOL) if i}
COLUMNS = (
    "_atom_site_type_symbol",
    "_atom_site_label",
    "_atom_site_symmetry_multiplicity",
    "_atom_site_fract_x",
    "_atom_site_fract_y",
    "_atom_site_fract_z",
    "_atom_site_occupancy",
)
CELL = tuple("_cell_length_" + s for s in "abc") + tuple(
    "_cell_angle_" + s for s in ("alpha", "beta", "gamma")
)


def parse(text, allowed=None):
    """Specialized reader for the full P1 cells emitted by pymatgen."""
    header, sep, data = text.partition(COLUMNS[-1])
    if not sep:
        raise ValueError("missing atom loop")
    stripped = header.split()
    if tuple(stripped[-7:]) != ("loop_", *COLUMNS[:-1]):
        raise ValueError("unsupported atom loop")
    fields = {}
    for line in header.splitlines():
        tokens = line.split(maxsplit=1)
        if len(tokens) == 2 and tokens[0].startswith("_"):
            fields[tokens[0]] = tokens[1]
    if fields.get("_symmetry_Int_Tables_number") != "1":
        raise ValueError("expected P1")
    entries = data.split()
    names = entries[::7]
    if not names or len(entries) != 7 * len(names) or set(entries[2::7] + entries[6::7]) != {"1"}:
        raise ValueError("expected occupied single sites")
    support = set(names)
    if not support <= NUMBERS.keys():
        raise ValueError("unexpected elements")
    if allowed is not None:
        mask = -1
        for symbol in support:
            mask &= allowed[symbol]
        if not mask:
            return None
    values = [float(fields[k]) for k in CELL]
    lattice = Lattice.from_parameters(*values)
    if not np.isclose(lattice.volume, float(fields["_cell_volume"]), rtol=2e-6):
        raise ValueError("volume check failed")
    frac = np.array([entries[j::7] for j in (3, 4, 5)], dtype=float).T
    if not np.isfinite(frac).all():
        raise ValueError("invalid positions")
    return [NUMBERS[s] for s in names], frac, lattice.matrix


def rows(counts, allowed):
    meta = json.loads(Path(__file__).with_name("additions.json").read_text())
    name = "gnome-id.zip"
    ROOT.mkdir(exist_ok=True)
    download((name, meta[name]))
    seen = set()
    with zipfile.ZipFile(ROOT / name) as z:
        for member in z.infolist():
            if member.is_dir():
                continue
            match = re.fullmatch(r"by_id/([0-9a-f]{10})\.CIF", member.filename)
            if not match or match[1] in seen or member.file_size > 2**20:
                raise ValueError("unexpected member in fixed archive")
            seen.add(match[1])
            cell = parse(z.read(member).decode(), allowed)
            counts["surveyed"] += 1
            if cell is None:
                counts["other_elements"] += 1
                continue
            yield match[1], *cell, False
    if len(seen) != 554054:
        raise ValueError("incomplete public archive")
