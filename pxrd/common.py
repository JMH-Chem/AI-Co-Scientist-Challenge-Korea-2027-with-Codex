"""Run from the working directory containing pxrd-challenge and external resources."""

import json
from pathlib import Path

import numpy as np
from scipy.ndimage import gaussian_filter1d, minimum_filter1d

STICK = np.dtype([("bin", "<u2"), ("value", "<f4")])
WAVELENGTH = 1.54184
GRID = np.linspace(5, 90, 4251)


def normalized(x):
    return x / max(np.linalg.norm(x), 1.0e-8)


def read_inputs(root=Path("pxrd-challenge/inputs")):
    rows = json.loads((root / "samples.json").read_text())
    ids = [r["sample_id"] for r in rows]
    with np.load(root / "profiles.npz") as z:
        assert ids == z["sample_ids"].tolist() and len(set(ids)) == len(ids)
        assert all(r["wavelength_angstrom"] == WAVELENGTH for r in rows)
        assert np.allclose(z["two_theta_deg"][::2], GRID)
        # Suppress the slowly varying background and resample at 0.02 degrees.
        y = gaussian_filter1d(z["profiles"], 1, axis=1)[:, ::2]
    y = np.maximum(0, y - gaussian_filter1d(minimum_filter1d(y, 81, axis=1), 20, axis=1))
    y /= np.maximum(y.max(1, keepdims=True), 1e-8)
    return ids, [frozenset(r["elements"]) for r in rows], y
