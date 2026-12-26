"""Validate a new, observation-only PXRD batch before any catalogue search."""

import argparse
import json
from pathlib import Path

import numpy as np
from pymatgen.core import Element

from pxrd.common import WAVELENGTH
from pxrd.refit.report import unique


def read(inputs):
    records = json.loads((inputs / "samples.json").read_bytes(), object_pairs_hook=unique)
    if not isinstance(records, list) or not records:
        raise ValueError("empty or malformed observation list")
    ids = []
    symbols = {e.symbol for e in Element}
    for row in records:
        if not isinstance(row, dict) or row.keys() != {
            "sample_id",
            "elements",
            "wavelength_angstrom",
        }:
            raise ValueError("only IDs, elements and wavelengths are permitted")
        sid, elements = row["sample_id"], row["elements"]
        if not isinstance(sid, str) or not sid.strip() or row["wavelength_angstrom"] != WAVELENGTH:
            raise ValueError("invalid ID or instrument")
        if (
            not isinstance(elements, list)
            or not elements
            or any(not isinstance(e, str) or e not in symbols for e in elements)
            or len(set(elements)) != len(elements)
        ):
            raise ValueError("invalid element set")
        ids.append(sid)
    with np.load(inputs / "profiles.npz", allow_pickle=False) as batch:
        if sorted(batch.files) != ["profiles", "sample_ids", "two_theta_deg"]:
            raise ValueError("unexpected arrays")
        if batch["sample_ids"].tolist() != ids or len(set(ids)) != len(ids):
            raise ValueError("profile order or ID uniqueness")
        angles = batch["two_theta_deg"]
        if (
            angles.shape != (8501,)
            or angles.dtype.kind != "f"
            or not np.allclose(angles, np.linspace(5, 90, 8501), atol=5e-6, rtol=0)
        ):
            raise ValueError("expected two theta 5 to 90 degrees, step 0.01")
        y = batch["profiles"]
        if (
            y.shape != (len(ids), len(angles))
            or y.dtype.kind != "f"
            or not np.isfinite(y).all()
            or y.min() < 0
            or not np.allclose(y.max(axis=1), 1, atol=1e-6, rtol=0)
        ):
            raise ValueError("expected finite nonnegative unit-maximum profiles")
    return records, angles, y


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    print("Validated observations", len(read(p.parse_args().inputs)[0]))
