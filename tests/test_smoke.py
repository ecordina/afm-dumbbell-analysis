"""Smoke test on a synthetic dumbbell: one E-like body with a tall B on it must give one object of class BE."""
import numpy as np

from afm_dumbbell import PARAMS_STANDARD, analyse_image


def synthetic(n=200, px=2.0):
    y, x = np.mgrid[0:n, 0:n]
    img = 0.05 * np.random.default_rng(0).standard_normal((n, n))
    body = 3.5 * np.exp(-(((x - 100) / 14.0) ** 8 + ((y - 100) / 4.0) ** 8))      # flat chain, ~3.5 nm high, ~30 nm long
    head = 6.0 * np.exp(-(((x - 112) ** 2 + (y - 100) ** 2) / (2 * 3.0 ** 2)))   # bump on one end
    return img + body + head, px


def test_one_dumbbell():
    img, px = synthetic()
    res = analyse_image(dict(image=img, px_nm=px, recon_mask=np.zeros(img.shape, bool)), PARAMS_STANDARD)
    o = res["objects"]
    assert len(o) == 1
    assert o.iloc[0].topology in ("BE", "EBE")
    assert len(res["bumps"]) == 1 and res["bumps"].h_max.iloc[0] > 8
