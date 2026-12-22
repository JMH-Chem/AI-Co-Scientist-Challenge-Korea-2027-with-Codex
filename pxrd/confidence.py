"""PhaseDifformer confidence gate on synthetic MP500 examples."""

from time import monotonic

import numpy as np
import torch
from torch import nn

from pxrd.guidance import install_bank
from pxrd.phase import BATCH, DIM, build, encoder, training_batch


class Confidence(nn.Module):
    def __init__(self):
        super().__init__()
        params = dict(
            d_model=DIM,
            nhead=4,
            num_layers=2,
            dim_feedforward=2 * DIM,
            dropout=0.0,
            layer_norm_eps=1e-5,
            positional_encoding_channels=[1, DIM, DIM],
            intensity_encoding_channels=[1, DIM, DIM],
            positional_encoding_use_bn=False,
            positional_encoding_use_dropout=False,
            positional_encoding_drop_prob=0.0,
            intensity_encoding_use_bn=False,
            intensity_encoding_use_dropout=False,
            intensity_encoding_drop_prob=0.0,
        )
        self.encoder_mixed = encoder.Encoder_w_cls(**params)
        self.encoder_database = encoder.Encoder_w_cls(**params)
        for layer in self.modules():
            if isinstance(layer, nn.TransformerEncoder):
                layer.use_nested_tensor = False

    def forward(self, bank, angle, y, mask, candidates):
        cls = self.encoder_mixed(angle, y, mask)
        idx = candidates.flatten()
        ref = self.encoder_database(
            bank.database_angle["mp_cpu"][idx],
            bank.database_intensity["mp_cpu"][idx],
            bank.database_mask["mp_cpu"][idx],
        )
        return (ref.view(len(cls), -1, DIM) * cls[:, None]).sum(-1) / DIM**0.5


def train_gate():
    torch.manual_seed(45)
    bank, _ = build(guided=True)
    install_bank(bank)
    model = Confidence()
    opt = torch.optim.AdamW(model.parameters(), lr=0.0006)
    rng = np.random.default_rng(45)
    refs = np.load("library.npy", mmap_mode="r")
    start = monotonic()
    losses = []
    for step in range(1, 1001):
        a, x, mask, _, first = training_batch(refs, rng)
        # The full upstream estimator jointly uses diffusion and BCE. Here we
        # pretrain only its classification term with one random negative per row.
        other = torch.randint(len(refs), (BATCH,))
        labels = torch.stack([torch.ones_like(first), (first == other).long()], 1)
        logits = model(bank, a, x, mask, torch.stack([first, other], 1))
        loss = nn.functional.binary_cross_entropy_with_logits(logits, labels.float())
        opt.zero_grad()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        opt.step()
        losses.append(loss.item())
        if step == 1 or step % 100 == 0:
            print("step", step, np.mean(losses[-100:]), round(monotonic() - start, 1), flush=True)
    torch.save(model.state_dict(), "gate.pt")


if __name__ == "__main__":
    train_gate()
