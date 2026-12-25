"""Calibrate a common Cu Kα doublet and rescore an input-only shortlist."""

import argparse
import json
import time
from multiprocessing import Pool
from pathlib import Path
from typing import NamedTuple

import numpy as np

from pxrd.common import WAVELENGTH
from pxrd.expand.sparse import load_refit
from pxrd.refit import run
from pxrd.refit.fit import Scan, positive
from pxrd.refit.profile import Shape, render
from pxrd.refit.rank import rerank
from pxrd.refit.retrieve import Catalogue
from pxrd.refit.select import read

# Wavelengths from pymatgen.analysis.diffraction.xrd.WAVELENGTHS.
WAVES = (1.54056, 1.54439)
ALPHA = 0.65
SD = 0.03


class Instrument(NamedTuple):
    split: bool
    width: float
    eta: float = 0.26
    alpha: float = ALPHA


def resolve(peaks, wavelength):
    out = peaks.copy()
    angle = np.radians(out[:, 0] / 2)
    out[:, 0] = 2 * np.degrees(np.arcsin(np.sin(angle) * (wavelength / WAVELENGTH)))
    return out


def doublet(peaks, h, step=0.01):
    """Two separate contributions, evaluated on the common observed angle grid."""
    shape = Shape(False, h.width, h.eta)
    return tuple(render(resolve(peaks, lam), shape, step) for lam in WAVES)


def mixture(pair, fraction):
    return fraction * pair[0] + (1 - fraction) * pair[1]


class Spectrum(Scan):
    def pair(self, rows, h, step=0.01):
        return np.stack([doublet(self.bragg(r), h, step) for r in rows], axis=1)

    def design(self, rows, shape, step=0.01):
        if not shape.split:
            return super().design(rows, shape, step)
        return mixture(self.pair(rows, shape, step), getattr(shape, "alpha", ALPHA))

    def refine(self, rows, shape, broad=False):
        if not shape.split:
            return super().refine(rows, shape, broad)
        h = Instrument(True, shape.width, shape.eta, getattr(shape, "alpha", ALPHA))
        if broad:
            h = super().refine(rows, h, broad=True)
        # Variable projection. Solve for the per-phase amplitudes, then update
        # width and the single intensity fraction shared by every phase.
        for _ in range(4):
            pair = self.pair(rows, h)
            raw = mixture(pair, h.alpha)
            x = self.full.project(raw)
            amps = positive(x, self.whiten)
            if not np.any(amps > 0):
                break
            derivative = amps @ (pair[0] - pair[1])
            wide = self.design(rows, h._replace(width=1.005 * h.width))
            thin = self.design(rows, h._replace(width=0.995 * h.width))
            change = amps @ (wide - thin) / 0.01
            A = np.vstack([x[amps > 0], self.full.project([derivative, change])])
            G = A @ A.T
            rhs = A @ (self.whiten - amps @ x)
            precision = 1 / (self.counts * SD**2)
            G[-2, -2] += precision
            rhs[-2] += precision * (ALPHA - h.alpha)
            # Relative width prevents a weak scan from having an ill-defined
            # unbounded step. Each iteration is restricted to a local region.
            G[-1, -1] += 1 / (self.counts * 0.2**2)
            da, dw = np.linalg.lstsq(G, rhs, rcond=1e-11)[0][-2:]
            h = h._replace(
                alpha=float(np.clip(h.alpha + da, 0.55, 0.76)),
                width=float(np.clip(h.width * np.clip(1 + dw, 0.8, 1.25), 0.030, 0.17)),
            )
            if abs(da) < 0.00005 and abs(dw) < 0.0001:
                break
        return h


def record_shape(item):
    return Instrument(item["split"], item["width"], alpha=item.get("alpha", ALPHA))


def task(i):
    sid = ids[i]
    q = source[sid]
    if not q["initial"][0]:
        return sid, q
    if any("shifted" in r for r in q["levels"]):
        raise ValueError("run instrumental calibration before scaled retrieval")
    scan = Spectrum(observations[i], run.db)
    rows = pool[i]
    cat = Catalogue(bank, rows, pool.sets(i, rows, bank), elements[i])
    h = Instrument(True, q["initial"][1])
    layers = [[tuple(r) for r in layer] for layer in q["shortlist"]]
    q["levels"] = rerank(scan, cat, layers, h)
    q["precise"] = len(scan.peaks)
    return sid, q


def main(args):
    global ids, observations, source, pool, bank, elements
    ids, elements, observations = run.read(args.inputs)
    source = read(args.original)
    if source.keys() != set(ids):
        raise ValueError("original predictions do not match observations")
    _, _, pool, bank = load_refit(elements)
    start = time.monotonic()
    with args.output.open("x") as f, Pool(args.workers, initializer=run.startup) as procs:
        n_split = 0
        for n, (sid, q) in enumerate(procs.imap(task, range(len(ids))), 1):
            n_split += int(q["initial"][0])
            print(json.dumps([sid, q], allow_nan=False, separators=(",", ":")), file=f)
            if n in (1, 10, len(ids)) or n % 200 == 0:
                print(n, n_split, round(time.monotonic() - start, 2), flush=True)


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("inputs", type=Path)
    p.add_argument("original", type=Path)
    p.add_argument("output", type=Path)
    p.add_argument("--workers", type=int, default=3)
    main(p.parse_args())
