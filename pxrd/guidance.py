"""Train the PhaseDifformer predictor that conditions on a candidate crystal."""

import numpy as np
import torch

from pxrd.phase import GRID, build, extract, train


def install_bank(model, refs=None):
    # Upstream populates the per-device dictionaries only for CUDA devices.
    if refs is None:
        refs = np.load("library.npy", mmap_mode="r")
    peaks, mask = map(np.stack, zip(*(extract(v / max(v.max(), 1e-8)) for v in refs)))
    intensity = np.take_along_axis(refs, peaks, axis=1)
    intensity /= intensity.max(1, keepdims=True).clip(min=1e-8)
    model.database_angle["mp_cpu"] = torch.tensor(np.deg2rad(GRID[peaks]), dtype=torch.float32)
    model.database_intensity["mp_cpu"] = torch.from_numpy(intensity)
    model.database_mask["mp_cpu"] = torch.from_numpy(mask)


if __name__ == "__main__":
    torch.manual_seed(42)
    guided, diffusion = build(guided=True)
    install_bank(guided)
    train(guided, diffusion, guided=True)
