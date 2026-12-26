"""Helpers of the Chapter 14 lessons c, f, h (depletion, reactivity loss,
burnable absorbers). Pure functions; the writer may move them to model.py."""
from __future__ import annotations

import numpy as np

import common as c
from common import model


def molar(nuc: str) -> float:
    """Molar mass (g/mol) from AME2020 when the overlay has the mass excess,
    else the mass number (U-239 and Pu-239 are not stored; the difference
    is below 0.03 %, negligible for gram inventories)."""
    try:
        return c.molar(nuc)
    except KeyError:
        return float(int(nuc.split("-")[1]))


def grams(atoms: float, nuc: str) -> float:
    return atoms * molar(nuc) / c.NA


def kinf_fit(lo: float = 5.0, hi: float = 50.0) -> dict:
    """Least-squares lines through the ANL k_inf(B) table over [lo, hi] %:
    k form k = k0 - a B and reactivity form rho = rho0 - A B."""
    bs, ks = c.kinf_table()
    sel = [(b, k) for b, k in zip(bs, ks) if lo <= b <= hi]
    b = [x for x, _ in sel]
    k = [y for _, y in sel]
    k0, slope_k, res_k = model.linear_fit(b, k)
    rho = [model.rho(y) for y in k]
    rho0, slope_r, res_r = model.linear_fit(b, rho)
    return dict(b=b, k=k, rho=rho, k0=k0, a=-slope_k, res_k=res_k,
                rho0=rho0, A=-slope_r, res_r=res_r)


def core_states(weights_ctrl: float = 1.0) -> dict:
    """BOL and EOL element burnups (%) and weights: 21 standard elements
    from the benchmark map and 4 control elements (25 % at BOL, weight
    weights_ctrl each). EOL = BOL + the 5 % step."""
    step = c.data.reg("hrr_cycle14.burnup_step_pct")
    bol, w = [], []
    for b, n in c.data.reg("hrr_cycle14.bol_burnup_counts"):
        bol += [float(b)] * int(n)
        w += [1.0] * int(n)
    nc = c.data.reg("hrr.n_control")
    bol += [float(c.data.reg("ch11.cfe_burnup_pct"))] * nc
    w += [weights_ctrl] * nc
    eol = [b + step for b in bol]
    return dict(bol=bol, eol=eol, w=w, step=step)


def mean_kinf(burnups, weights) -> float:
    w = np.asarray(weights, float)
    k = np.array([c.kinf_of_b(b) for b in burnups])
    return float(np.sum(w * k) / np.sum(w))


def mean_rhoinf(burnups, weights) -> float:
    w = np.asarray(weights, float)
    r = np.array([model.rho(c.kinf_of_b(b)) for b in burnups])
    return float(np.sum(w * r) / np.sum(w))
