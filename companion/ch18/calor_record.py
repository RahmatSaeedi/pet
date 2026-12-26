"""The synthetic calorimeter record shared by lesson sec-ch18-f-gamma and
WE 18-11 (A-354, A-359): an aluminium sample with uniform gamma heating q,
specific heat c_p of aluminium (benchmark PARET value, Chapter 13) and a
Newton heat-loss coefficient h_L, sampled every dt with Gaussian noise.
"""
from __future__ import annotations

import numpy as np

from common import data, model, t18


def params():
    c = t18("calorimeter")
    cp = float(data.reg("hrr_safety13.clad_cp"))
    return c, cp


def build(seed: int | None = None):
    c, cp = params()
    t = np.arange(0.0, c["t_end_s"] + c["dt_s"] / 2, c["dt_s"])
    true = model.calorimeter_temperature(t, c["q_true_W_per_g"], cp, c["loss_W_per_gK"])
    rng = np.random.default_rng(c["seed"] if seed is None else seed)
    meas = true + c["noise_K"] * rng.standard_normal(len(t))
    meas[0] = 0.0 + c["noise_K"] * rng.standard_normal()
    return t, meas, true


def initial_slope(t, y, n):
    """Least-squares slope of the first n points (line through the data)."""
    tt, yy = t[:n], y[:n]
    tm, ym = tt.mean(), yy.mean()
    return float(((tt - tm) * (yy - ym)).sum() / ((tt - tm) ** 2).sum())
