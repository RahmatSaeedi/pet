"""Chapter 30, helper B: functions of the half-life lessons (f).

Pure functions, tested in companion/tests/test_ch30_f.py.
"""
from __future__ import annotations

import math

import numpy as np

import model as m


def interval_counts(rate0: float, lam: float, delta: float, n: int,
                    const_rate: float = 0.0) -> np.ndarray:
    """Expected counts in n successive intervals of length delta (s):
    exact integral of rate0 e^{-lam t} plus a constant rate."""
    t0 = np.arange(n) * delta
    return (rate0 / lam * (np.exp(-lam * t0) - np.exp(-lam * (t0 + delta)))
            + const_rate * delta)


def midpoints(delta: float, n: int) -> np.ndarray:
    return (np.arange(n) + 0.5) * delta


def counts_dead_time(rate0: float, lam: float, delta: float, n: int,
                     tau: float, sub: int = 400) -> np.ndarray:
    """Expected RECORDED counts per interval with a non-paralyzable dead
    time tau: m(t) = R(t) / (1 + R(t) tau), integrated on a fine grid."""
    out = np.zeros(n)
    for i in range(n):
        t = i * delta + (np.arange(sub) + 0.5) * delta / sub
        r = rate0 * np.exp(-lam * t)
        out[i] = np.sum(r / (1.0 + r * tau)) * delta / sub
    return out


def fit_half_life(t: np.ndarray, n: np.ndarray):
    """WLS of ln N on t. Returns T_half, u_T, lam, u_lam, chi2, dof, residuals."""
    lam, c0, cov, chi2, dof, res = m.wls_exp(t, n)
    u_lam = math.sqrt(cov[1, 1])
    th, uth = m.half_life_from_lambda(lam, u_lam)
    return th, uth, lam, u_lam, chi2, dof, res


def chi2_pvalue(chi2: float, dof: int) -> float:
    from scipy.stats import chi2 as c2
    return float(c2.sf(chi2, dof))


def sign_counts(res: np.ndarray) -> tuple[int, int]:
    s = np.sign(res)
    return int(np.sum(s > 0)), int(np.sum(s < 0))
