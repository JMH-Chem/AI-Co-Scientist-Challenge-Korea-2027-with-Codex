"""Recursive PhaseDifformer inference combining the two trained noise predictors."""

import numpy as np
import torch
from scipy.ndimage import gaussian_filter1d

from pxrd.confidence import Confidence
from pxrd.guidance import install_bank
from pxrd.phase import GRID, build, decompose, read_inputs
from pxrd.select import load_candidates


def load(model, name):
    model.load_state_dict(torch.load(name + ".pt", map_location="cpu", weights_only=True))
    return model.eval()


def cache_condition(model, a, x, mask, chosen=None):
    # The conditioning stream is invariant over the DDIM steps. Keep the
    # upstream modules and evaluate this stream just once per residual.
    if chosen is None:
        mixed = model.encoder_single(a, x, mask)
    else:
        index = chosen.flatten()
        ref_mask = model.database_mask["mp_cpu"][index]
        ref = model.encoder_single(
            model.database_angle["mp_cpu"][index],
            model.database_intensity["mp_cpu"][index],
            ref_mask,
        )
        mixed = model.encoder_mixed_pretransform(a, x, mask)
        mixed = model.encoder_mixed(mixed, ref, mask, ref_mask)[0]
    pad = torch.cat([torch.zeros(len(x), 1, dtype=torch.bool), mask], dim=1)

    def forward(noisy, t):
        time = model.time_encoder(t[:, None]).unsqueeze(1)
        inputs = torch.cat([time, mixed], dim=1)
        noise = model.encoder_noisy(a.contiguous(), noisy.contiguous(), mask.contiguous())
        return model.decoder(model.inject_layer(inputs, noise.contiguous(), pad, mask))

    return forward


@torch.inference_mode()
def run():
    plain, diffusion = build()
    guided, _ = build(guided=True)
    load(plain, "phase")
    load(guided, "guided")
    gate = load(Confidence(), "gate")
    ids, elements, y = read_inputs()
    _, _, pool, refs = load_candidates(elements)
    if not hasattr(refs, "dense"):
        install_bank(guided)
    parts, prob, confidence = [], [], []

    def condition(live, a, x, positions):
        # Prefilter the current residual to five candidates by cosine similarity.
        peak_grid = np.zeros((len(x), len(GRID)), dtype="f")
        np.add.at(peak_grid, (np.arange(len(x))[:, None], positions[live.numpy()]), x.numpy())
        query = gaussian_filter1d(peak_grid, 5.0, axis=1)
        candidates = np.zeros((len(x), 5), dtype="int64")
        available = torch.zeros(len(x), dtype=torch.bool)
        for j, idx in enumerate(live.tolist()):
            possible = np.array(pool[start + idx], dtype=int)
            if len(possible):
                available[j] = True
                top = np.argsort(refs[possible] @ query[j])[-5:][::-1]
                candidates[j] = np.resize(possible[top], 5)
        if hasattr(refs, "dense"):
            # Cache only the five candidates per residual needed by this batch.
            keys, local = np.unique(candidates.ravel(), return_inverse=True)
            install_bank(guided, refs.dense(keys))
            candidates = local.reshape(candidates.shape)
        candidates = torch.from_numpy(candidates)
        scores = gate(guided, a, x, x < 0.01, candidates).sigmoid()
        weight, best = scores.max(dim=1)
        weight[(weight < 0.5) | ~available] = 0
        chosen = candidates.gather(1, best[:, None])
        weight = weight[:, None]
        confidence.extend(weight[:, 0].tolist())

        use = weight[:, 0] > 0
        uncond = cache_condition(plain, a, x, x < 0.01)
        if use.any():
            cond = cache_condition(guided, a[use], x[use], x[use] < 0.01, chosen[use])

        def predict(angle, observed, noisy, t, mask):
            u = uncond(noisy, t)
            if use.any():
                g = cond(noisy[use], t[use])
                u[use] = g * weight[use] + u[use] * (1 - weight[use])
            return (u,)

        return predict

    torch.manual_seed(43)
    for start in range(0, len(y), 64):
        p, active = decompose(plain, diffusion, y[start : start + 64], condition)
        parts.append(p)
        prob.append(active)
        if start % 320 == 0:
            print("inference", start, np.bincount(active.sum(1).astype(int)), flush=True)
    print("guided calls", np.count_nonzero(confidence), "/", len(confidence), flush=True)
    np.savez(
        "combined.npz",
        ids=ids,
        grid=GRID,
        parts=np.concatenate(parts),
        prob=np.concatenate(prob),
        confidence=confidence,
    )


if __name__ == "__main__":
    run()
