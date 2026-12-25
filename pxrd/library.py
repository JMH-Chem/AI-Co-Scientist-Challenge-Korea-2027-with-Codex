"""Generate ideal Cu diffraction patterns from independent MP500 structures."""

import sqlite3
from functools import lru_cache
from multiprocessing import Pool
from pathlib import Path
from time import monotonic

import numpy as np
from pymatgen.analysis.diffraction.xrd import ATOMIC_SCATTERING_PARAMS
from pymatgen.core import Element, Structure
from scipy.ndimage import gaussian_filter1d

from pxrd.common import GRID, WAVELENGTH, read_inputs

SYMBOL = [""] + [Element.from_Z(i).symbol for i in range(1, 119)]
MAX_G = 2 * np.sin(np.deg2rad(GRID[-1] / 2)) / WAVELENGTH
MIN_G = 2 * np.sin(np.deg2rad(GRID[0] / 2)) / WAVELENGTH


def expanded():
    return Path("expanded.db").is_file()


def connect():
    if expanded():
        from pxrd.expand.layer import open_bank

        return open_bank()
    return sqlite3.connect("file:MP500.db?mode=ro&immutable=1", uri=True)


def decode(row):
    nums, pos, cell = row
    return (
        np.frombuffer(nums, "<i4"),
        np.frombuffer(pos, "<f8").reshape(-1, 3),
        np.frombuffer(cell, "<f8").reshape(3, 3),
    )


def get_structure(db, idx):
    z, xyz, lat = decode(
        db.execute("select numbers,positions,cell from systems where id=?", (int(idx),)).fetchone()
    )
    return Structure(lat, z.tolist(), xyz, coords_are_cartesian=True)


def masks(sets):
    """Each bit indicates an input whose element list contains the given element."""
    bits = {s: 0 for s in SYMBOL}
    for i, syms in enumerate(sets):
        for sym in syms:
            bits[sym] |= 1 << i
    return bits


def eligible(bits, syms):
    value = -1
    for sym in syms:
        value &= bits[sym]
    return value


@lru_cache(maxsize=100)
def half_indices(h, k, ell):
    # Friedel pairs have identical intensities, and the profiles are normalized.
    a, b, c = np.mgrid[0 : h + 1, -k : k + 1, -ell : ell + 1]
    return np.stack([a, b, c], axis=-1)[(a > 0) | (b > 0) | ((b == 0) & (c > 0))].astype(float)


def pattern(z, xyz, lat):
    hkl = half_indices(*np.floor(np.linalg.norm(lat, axis=1) * MAX_G + 1e-8).astype(int))
    g = hkl @ np.linalg.inv(lat).T
    r2 = np.einsum("ij,ij->i", g, g)
    valid = (r2 >= MIN_G**2) & (r2 <= MAX_G**2)
    g, s2 = g[valid], r2[valid] / 4
    # Atomic form factors and Lorentz-polarization convention from pymatgen XRDCalculator.
    real, imag = np.zeros((2, len(g)))
    for number in np.unique(z):
        ab = ATOMIC_SCATTERING_PARAMS[SYMBOL[number]]
        f = number - 41.78214 * s2 * sum(a * np.exp(-b * s2) for a, b in ab)
        pos = (2 * np.pi) * xyz[z == number].T
        for i in range(0, len(g), 1024):
            sl = slice(i, i + 1024)
            angle = g[sl] @ pos
            real[sl] += f[sl] * np.cos(angle).sum(1)
            imag[sl] += f[sl] * np.sin(angle).sum(1)
    theta = np.arcsin(np.sqrt(s2) * WAVELENGTH)
    weights = (real**2 + imag**2) * (1 + np.cos(2 * theta) ** 2) / (s2 * np.cos(theta))
    idx = np.rint((np.degrees(2 * theta) - GRID[0]) * 50).astype(int)
    line = np.bincount(idx, weights, minlength=len(GRID))
    y = gaussian_filter1d(line, 5.0, mode="constant")
    return (y / max(np.linalg.norm(y), 1e-10)).astype("f")


def compute(task):
    i, row = task
    return i, pattern(*decode(row))


def build():
    start = monotonic()
    bits = masks(read_inputs()[1])
    db = connect()
    keys, syms = [], []
    for i, numbers in db.execute("select id,numbers from systems order by id"):
        symbols = sorted({SYMBOL[n] for n in np.frombuffer(numbers, "<i4")})
        if symbols and eligible(bits, symbols):
            keys.append(i)
            syms.append(" ".join(symbols))
    rows = {i: j for j, i in enumerate(keys)}
    print(len(keys), flush=True)
    profiles = np.lib.format.open_memmap(
        "library.npy", mode="w+", dtype="f", shape=(len(keys), len(GRID))
    )
    query = "select id,numbers,positions,cell from systems order by id"

    def tasks():
        for i, *row in connect().execute(query):
            if i in rows:
                yield rows[i], row

    with Pool(2) as pool:
        for j, (i, y) in enumerate(pool.imap_unordered(compute, tasks(), chunksize=24)):
            profiles[i] = y
            if j % 5000 == 0:
                print(j, round(monotonic() - start, 1), flush=True)
    profiles.flush()
    np.savez("index.npz", keys=keys, syms=syms)


if __name__ == "__main__":
    build()
