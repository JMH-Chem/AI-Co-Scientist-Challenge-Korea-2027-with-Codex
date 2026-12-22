"""Use the public XDecomposer separation checkpoint, with strict key validation."""

import sys
from pathlib import Path
from time import monotonic

import numpy as np
import torch

from pxrd.common import GRID, read_inputs

sys.path.insert(0, str(Path("XDecomposer").resolve()))
from src.models.xdecomposer import build_xdecomposer
from src.models.xrd_transformer import XRDMaskedAutoencoder


def load_model():
    (checkpoint,) = Path().glob("*checkpoints/sepration/latest.pt")
    state = torch.load(checkpoint, map_location="cpu", weights_only=True)
    cfg = state["config"]
    mae = torch.load(
        checkpoint.parents[1] / "pretrain/checkpoint_latest.pt",
        map_location="cpu",
        weights_only=True,
    )["config"]
    encoder = XRDMaskedAutoencoder(
        xrd_length=cfg["xrd_length"],
        d_model=mae.get("d_model", 768),
        n_layers=mae.get("n_layers", 4),
        n_heads=mae.get("n_heads", 12),
        decoder_d_model=mae.get("decoder_dim", 512),
        decoder_n_layers=mae.get("decoder_layers", 4),
    )
    model = build_xdecomposer(
        encoder,
        num_sources=cfg["num_phases"],
        cnn_channels=cfg["cnn_channels"],
        cnn_kernels=cfg["cnn_kernels"],
        cnn_strides=cfg["cnn_strides"],
        use_transformer=not cfg.get("no_transformer", False),
        use_film=not cfg.get("no_film", False),
        use_skip_connections=not cfg.get("no_skip_connections", False),
        mask_type=cfg.get("mask_type", "soft"),
    )
    model.load_state_dict(
        {k.removeprefix("module."): v for k, v in state["model_state_dict"].items()}, strict=True
    )
    return model.eval(), cfg["xrd_length"]


@torch.inference_mode()
def infer():
    model, length = load_model()
    ids, _, y = read_inputs()
    grid = np.linspace(10, 80, length)
    x = np.asarray([np.interp(grid, GRID, row) for row in y], dtype=np.float32)
    x /= np.maximum(x.max(1, keepdims=True), 1e-8)
    parts, prob = [], []
    t = monotonic()
    for i, batch in enumerate(torch.from_numpy(x[:, None]).split(8)):
        preds, logits = model(batch)
        parts.append(preds.numpy())
        prob.append(logits.sigmoid().numpy())
        if i % 20 == 0:
            print(i, preds.shape, prob[-1][0], round(monotonic() - t, 2), flush=True)
    np.savez("xdec.npz", ids=ids, grid=grid, parts=np.concatenate(parts), prob=np.concatenate(prob))


if __name__ == "__main__":
    infer()
