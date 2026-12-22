import unittest

import torch

from pxrd.combined import cache_condition
from pxrd.phase import build


class TestConditioning(unittest.TestCase):
    @torch.inference_mode()
    def test_cached_encoders_match_upstream(self):
        torch.manual_seed(47)
        a, x, z = torch.rand(3, 4, 16)
        mask = x < 0.2
        t = torch.rand(4)
        for guided in (False, True):
            model, _ = build(guided)
            model.eval()
            chosen = None
            args = ()
            if guided:
                model.database_angle["mp_cpu"] = a
                model.database_intensity["mp_cpu"] = x
                model.database_mask["mp_cpu"] = mask
                chosen = torch.arange(4).flip(0)[:, None]
                args = (chosen, "mp")
            out = model(a, x, z, t, mask, *args)[0]
            cached = cache_condition(model, a, x, mask, chosen)
            torch.testing.assert_close(cached(z, t), out, rtol=0, atol=0)
