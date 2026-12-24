"""Index all allowed reciprocal spacings. No phase intensities or CIF labels required."""

import argparse
import json
import time
from pathlib import Path

import numpy as np
import pxrd_lattice
from scipy.ndimage import gaussian_filter1d, maximum_filter1d
from scipy.signal import fftconvolve

from pxrd.library import connect
from pxrd.refit.profile import Shape, estimate_counts, kernel


class Builder:
    def __init__(self, folder):
        self.folder = folder
        folder.mkdir(parents=True, exist_ok=False)
        self.file = (folder / "lattice.bin").open("xb", buffering=2**20)
        self.spans = (folder / "offsets.bin").open("xb", buffering=2**20)
        self.size = 0

    def add(self, cells):
        lengths, data = pxrd_lattice.grid(np.ascontiguousarray(cells, dtype=float))
        if len(data) != lengths.sum() * 3:
            raise ValueError("invalid line count")
        starts = (lengths.cumsum(dtype=np.int64) - lengths) * 3 + self.file.tell()
        self.file.write(data)
        self.spans.write(np.stack([starts, lengths], axis=1).astype("<i8").tobytes())
        self.size += len(lengths)
        return lengths

    def close(self):
        self.file.close()
        self.spans.close()
        (self.folder / "info.json").write_text(json.dumps(dict(cells=self.size)))


class Atlas:
    def __init__(self, folder):
        self.data = np.memmap(folder / "lattice.bin", "u1", "r")
        self.spans = np.memmap(folder / "offsets.bin", "<i8", "r").reshape(-1, 2)
        end = self.spans[-1]
        if end[0] + 3 * end[1] != self.data.size:
            raise ValueError("truncated lattice index")
        if len(self.spans) != json.loads((folder / "info.json").read_text())["cells"]:
            raise ValueError("missing lattice rows")

    def describe(self, rows, probe):
        return pxrd_lattice.signals(self.data, self.spans[rows], probe)


def build(directory):
    db = connect()
    out = Builder(directory)
    t = time.monotonic()
    cur = db.execute("select id,cell from systems order by id")
    while rows := cur.fetchmany(8192):
        if rows[0][0] != out.size + 1 or rows[-1][0] != out.size + len(rows):
            raise ValueError("nonsequential database")
        cells = np.frombuffer(b"".join(s for _, s in rows), "<f8").reshape(-1, 3, 3)
        out.add(cells)
        if out.size % 262144 == 0:
            print(out.size, out.file.tell(), round(time.monotonic() - t, 2), flush=True)
    db.close()
    print(out.size, out.file.tell(), round(time.monotonic() - t, 2), flush=True)
    out.close()


def probes(y, shape, counts=None):
    """Matched peak response in intensity and variance-stabilized domains.

    Reward agreement in the center, resolving nearby peak positions when the
    data have the necessary signal-to-noise ratio. All estimates use inputs only.
    """
    if counts is None:
        counts = estimate_counts(y)
    y = np.asarray(y, float)
    theta = np.linspace(5, 90, len(y))
    profile = kernel(shape.width, shape.eta, 0.01)[0]
    scan = np.stack([y, 2.0 * np.sqrt(counts * np.maximum(y, 0.0) + 0.375)])
    smooth = fftconvolve(scan, profile[None, :], axes=1, mode="same")
    width = np.clip(4.0 * shape.width, 0.4, 1.0)
    smooth -= gaussian_filter1d(smooth, width / 0.01, axis=1, mode="nearest")
    measured = np.zeros_like(smooth)
    power = np.full_like(theta, profile @ profile)
    if shape.split:
        angles = [
            2 * np.degrees(np.arcsin(np.sin(np.radians(theta / 2)) * lam / 1.54184))
            for lam in [1.54060, 1.54440]
        ]
        for x, w in zip(angles, [2 / 3, 1 / 3]):
            for j in range(len(scan)):
                measured[j] += w * np.interp(x, theta, smooth[j], left=0.0, right=0.0)
        auto = np.correlate(profile, profile, mode="full")[len(profile) - 1 :]
        overlap = np.interp((angles[1] - angles[0]) * 100, np.arange(len(auto)), auto, right=0)
        power = (5 * power + 4 * overlap) / 9
    else:
        measured = smooth
    a = np.maximum(0, measured[0] / power)
    z = np.maximum(0, measured[1] / np.sqrt(power))
    size = max(3, 2 * round(50 * shape.width) + 1)
    strongest = maximum_filter1d(z, size=size)
    axis = np.arange(42501) * 0.2
    height, snr, peak = [np.interp(axis, np.arange(len(y)), v) for v in [a, z, strongest]]
    offset = np.maximum(peak - snr, 0)
    # Allow moderate position deviations at high SNR. The sharper statistic
    # is useful when distinguishing pseudometric degeneracy from exact alignment.
    q = snr * np.exp(-offset / (0.24 + 0.025 * peak))
    sharp = snr * np.exp(-offset * np.maximum(peak, 1.0) / 3.0)
    return np.ascontiguousarray(np.column_stack([snr, q, height, sharp]), dtype="f")


def observed_shape(record):
    split, width, _ = record["initial"]
    return Shape(split, width)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    build(parser.parse_args().directory)
