"""CPU retraining of PhaseDifformer's unguided diffusion branch on MP500 mixtures."""

import sys
from pathlib import Path
from time import monotonic

import numpy as np
import torch
import yaml
from scipy.ndimage import gaussian_filter1d
from scipy.signal import find_peaks

from pxrd.common import GRID, read_inputs

sys.path.insert(0, str(Path("PhaseDifformer").resolve()))
from Model.model import ModelDifTransFormer
from Model.model import encoder as encoder
from Model.utils import DDPM

SOURCE = Path("PhaseDifformer")
PEAKS = 40
DIM = 48
STEPS = 2000
BATCH = 32


def build(guided=False):
    cfg = yaml.safe_load((SOURCE / "Config/config_without_guidance.yaml").read_text())
    for layer in [cfg["Encoder"]["without_guidance"]["single"], cfg["EncoderNoisy"]]:
        layer.update(
            d_model=DIM,
            nhead=4,
            num_layers=2,
            dim_feedforward=2 * DIM,
            positional_encoding_channels=[1, DIM, DIM],
            intensity_encoding_channels=[1, DIM, DIM],
        )
    cfg["InjectLayer"].update(
        d_model=DIM,
        nhead=4,
        num_layers=2,
        dim_feedforward=2 * DIM,
        layer_order_for_src1=["c", "s"],
        layer_order_for_src2=["n", "n"],
    )
    cfg["Decoder"]["mlp_channels"] = [DIM, DIM, 1]
    cfg["TimeEncoder"]["channels"] = [1, DIM, DIM]
    if guided:
        enc = cfg["Encoder"]
        enc["encoder_name"] = "with_guidance"
        enc["with_guidance"]["single"] = enc["without_guidance"]["single"]
        enc["with_guidance"]["mixed"].update(
            d_model=DIM,
            nhead=4,
            dim_feedforward=2 * DIM,
            layer_order_for_src1=["c", "s"],
            layer_order_for_src2=["n", "n"],
        )
    model = ModelDifTransFormer(
        cfg["Encoder"],
        cfg["EncoderNoisy"],
        cfg["InjectLayer"],
        cfg["Decoder"],
        cfg["TimeEncoder"],
        cfg["Diffusion"],
        {},
    )
    # Avoid the nested tensor inference fast path when peak lists are padded.
    for layer in model.modules():
        if isinstance(layer, torch.nn.TransformerEncoder):
            layer.use_nested_tensor = False
    return model, DDPM(cfg["Encoder"], cfg["EncoderNoisy"], cfg["Diffusion"])


def extract(y):
    peak = find_peaks(y, height=0.03, prominence=0.02, distance=6)[0]
    if not len(peak):
        peak = np.array([y.argmax()])
    best = np.sort(peak[np.argsort(y[peak])[-PEAKS:]])
    return np.pad(best, (0, PEAKS - len(best))), np.arange(PEAKS) >= len(best)


def training_batch(refs, rng):
    indices = rng.integers(len(refs), size=(BATCH, 4))
    n = rng.integers(1, 5, size=BATCH)
    x = refs[indices]
    scale = rng.uniform(0.15, 1.0, size=(BATCH, 4)) * (np.arange(4) < n[:, None])
    x *= (scale / x.max(2))[:, :, None]
    mixture = x.sum(1)
    norm = mixture.max(1, keepdims=True)
    mixture /= norm
    # Removing the first randomly sampled phase gives an exchangeable residual.
    remaining = x[:, 1:].sum(1) / norm
    remaining[n == 1] = mixture[n == 1]
    peaks, mask = map(np.stack, zip(*map(extract, mixture)))
    angles = np.deg2rad(GRID[peaks] + rng.normal(0, 0.035, peaks.shape))
    target = np.take_along_axis(remaining, peaks, axis=1)
    observed = np.take_along_axis(mixture, peaks, axis=1)
    observed *= rng.normal(1.0, 0.06, observed.shape)
    return (
        torch.tensor(angles, dtype=torch.float32),
        torch.from_numpy(observed),
        torch.from_numpy(mask),
        torch.from_numpy(target),
        torch.from_numpy(indices[:, 0]),
    )


def train(model, diffusion, guided=False):
    rng = np.random.default_rng(42)
    refs = np.load("library.npy", mmap_mode="r")
    optimizer = torch.optim.AdamW(model.parameters(), lr=0.0006)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, STEPS, eta_min=0.00003)
    model.train()
    start = monotonic()
    losses = []
    for step in range(1, STEPS + 1):
        angles, observed, mask, target, first = training_batch(refs, rng)
        noisy, time, noise = diffusion.diffusion_process(target)
        extra = (first[:, None], "mp") if guided else ()
        pred = model(angles, observed, noisy, time, mask, *extra)[0]
        loss = ((pred - noise)[~mask] ** 2).mean()
        if not torch.isfinite(loss):
            raise ValueError("Non-finite noise loss")
        optimizer.zero_grad()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        optimizer.step()
        scheduler.step()
        losses.append(loss.item())
        if step == 1 or step % 100 == 0:
            print("step", step, np.mean(losses[-100:]), round(monotonic() - start, 1), flush=True)
    torch.save(model.state_dict(), "guided.pt" if guided else "phase.pt")


def sample(model, diffusion, a, observed, mask):
    # Deterministic DDIM updates on a subsampled version of the upstream schedule.
    z = torch.randn_like(observed)
    schedule = np.linspace(diffusion.t_max - 1, 0, 24, dtype=int)
    for step, t in enumerate(schedule):
        time = diffusion.times[t].expand(len(a))
        noise = model(a, observed, z, time, mask)[0]
        alpha = diffusion.alpha_bars[t]
        estimate = ((z - (1 - alpha).sqrt() * noise) / alpha.sqrt()).clamp(0, 1)
        if step + 1 < len(schedule):
            next_alpha = diffusion.alpha_bars[schedule[step + 1]]
            z = next_alpha.sqrt() * estimate + (1 - next_alpha).sqrt() * noise
    return torch.minimum(estimate, observed).masked_fill(mask, 0)


@torch.inference_mode()
def decompose(model, diffusion, y, condition=None):
    positions, mask = map(np.stack, zip(*map(extract, y)))
    a = torch.tensor(np.deg2rad(GRID[positions]), dtype=torch.float32)
    obs = torch.from_numpy(np.take_along_axis(y, positions, axis=1)).masked_fill_(
        torch.from_numpy(mask), 0
    )
    residual = obs.clone()
    parts = torch.zeros(len(y), 4, PEAKS)
    live = torch.arange(len(y))
    for k in range(4):
        if not len(live):
            break
        if k == 3:
            parts[live, k] = residual[live]
            break
        scale = residual[live].amax(1, keepdim=True).clamp(min=1e-8)
        x = residual[live] / scale
        predictor = model if condition is None else condition(live, a[live], x, positions)
        rem = sample(predictor, diffusion, a[live], x, x < 0.01) * scale
        removed = residual[live] - rem
        # Approximate the paper's fitted-pattern Rp stopping test in peak space.
        basis = torch.cat([parts[live, :k], rem[:, None]], dim=1).transpose(1, 2)
        target = obs[live, :, None]
        err = (basis @ (torch.linalg.pinv(basis) @ target) - target).norm(dim=1)[:, 0]
        stop = (err < 0.1 * obs[live].norm(dim=1)) | (removed.amax(1) < 0.01) | (rem.amax(1) < 0.03)
        parts[live, k] = torch.where(stop[:, None], residual[live], removed)
        residual[live] = rem
        live = live[~stop]
    profiles = np.zeros((len(y), 4, len(GRID)), dtype="f")
    np.add.at(
        profiles,
        (np.arange(len(y))[:, None, None], np.arange(4)[None, :, None], positions[:, None, :]),
        parts.numpy(),
    )
    return gaussian_filter1d(profiles, 5, axis=-1), (parts.amax(2) > 0).float().numpy()


def run():
    torch.manual_seed(42)
    model, diffusion = build()
    if Path("phase.pt").is_file():
        model.load_state_dict(torch.load("phase.pt", map_location="cpu", weights_only=True))
    else:
        train(model, diffusion)
    torch.manual_seed(43)
    model.eval()
    ids, _, y = read_inputs()
    parts, prob = [], []
    for i in range(0, len(y), 64):
        p, active = decompose(model, diffusion, y[i : i + 64])
        parts.append(p)
        prob.append(active)
        if i % 320 == 0:
            print("inference", i, np.bincount(active.sum(1).astype(int)), flush=True)
    np.savez(
        "phase.npz", ids=ids, grid=GRID, parts=np.concatenate(parts), prob=np.concatenate(prob)
    )


if __name__ == "__main__":
    run()
