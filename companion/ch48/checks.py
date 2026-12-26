r"""Chapter 48 validation pairs (D-928, D-935a, D-938, D-945).

Each pair is two routes to ONE quantity. The unrounded values go to
expected/valid.json, read by gen_tables.py, so the printed table never quotes
rounded text.  The `kind` of each row is authored here and says what the two
routes do differently:

  indep   different data, implementation or physics
  same    same model, one route exact and the other an approximation or a
          numerical evaluation of it (D-935a, fourth category)
  cons    a consistency or re-run check: the same arithmetic seen twice

Every quantity is deterministic (no sampling), so no standard error applies.
"""
from __future__ import annotations

import json
import math
import os

import numpy as np
from scipy import integrate

import common as c
import l_d
import l_h
from common import m, Report

LAM = c.lam_n16()
OUT = os.path.join(c.ROOT, "companion", "ch48", "expected", "valid.json")


def lmtd_pair():
    s = l_d.streams()
    Lc = m.lmtd_counter(s["Th_in"], s["Th_out"], s["Tc_in"], s["Tc_out"])
    UA = l_d.DUTY / Lc
    n = 20000
    dx = 1.0 / n
    Th = s["Th_in"]
    for _ in range(n):
        Tc = s["Tc_out"] - (s["Th_in"] - Th) * s["Ch"] / s["Cc"]
        Th -= UA * dx * (Th - Tc) / s["Ch"]
    return s["Th_out"], Th


def ntu_pair():
    d = l_d.ntu()
    return d["eps"], m.eff_counter(d["NTU"], d["Cr"])


def drain_pair():
    D, K = c.INV["drain_pipe_D_m"], c.INV["drain_K"]
    a = m.area_circle(D)
    zb = c.INV["break_depth_m"]
    exact = m.torricelli_time(c.A_SURF, a, zb, zb / 4, K)
    h, t, dt = zb, 0.0, 0.05
    while h > zb / 4:
        h -= dt * m.torricelli_flow(a, h, K) / c.A_SURF
        t += dt
    return exact, t


def tank_pair():
    t_h, n = c.N16T["decay_tank_hold_s"], int(c.N16T["tank_baffle_n_cells"])
    closed = m.tanks_in_series_factor(LAM, t_h, n)
    x = np.zeros(n)
    dt, t, k = 0.01, 0.0, n / t_h
    while t < 600.0:
        prev = 1.0
        for i in range(n):
            x[i] += dt * (k * (prev - x[i]) - LAM * x[i])
            prev = x[i]
        t += dt
    return closed, float(x[-1])


def surface_pair():
    Ew, _, muw = c.photon_table("water")[0], None, c.photon_table("water")[1]
    mu6 = c.loglog(Ew, Ew, muw, 6.129)
    f = lambda z, rho: (2 * math.pi * rho * math.exp(-mu6 * math.hypot(rho, z))
                        / (4 * math.pi * (rho * rho + z * z)))
    L = 40.0 / mu6
    num, _ = integrate.dblquad(f, 0.0, L, lambda rho: 1e-9, lambda rho: L)
    return 1.0 / (2 * mu6), num


def decay_pair():
    return c.ww_ratio(3600.0), c.decay_ratio(3600.0)


def inventory_pair():
    inv = l_h.source()["inv"]
    C0 = c.ch32("n16.concentration_core_exit")
    S = c.ch32("n16.rate_per_O16_atom") * m.oxygen_density(0.99804)
    tc = -math.log(1.0 - C0 / S) / LAM
    Q = inv * LAM / C0
    return inv, S * Q * tc


def _brk(D):
    import l_a
    e = {d: x for d, x, _ in l_a.FIG3}[D]
    return l_a.Z_HOLE - l_a.breaker_run(D / 1e3), e * l_a.Z_HOLE


ROWS = [
    ("break30", "indep", lambda: _brk(30)),
    ("break40", "indep", lambda: _brk(40)),
    ("break55", "indep", lambda: _brk(55)),
    ("lmtd", "indep_na", lmtd_pair),
    ("ntu", "cons", ntu_pair),
    ("drain", "same", drain_pair),
    ("tank", "cons", tank_pair),
    ("surface", "same", surface_pair),
    ("decay", "indep", decay_pair),
    ("inventory", "same", inventory_pair),
]


def main():
    r = Report()
    out = {}
    r.line("Validation pairs: route A, route B, relative difference")
    for name, kind, fn in ROWS:
        a, b = fn()
        kind = "same" if kind == "indep_na" else kind
        out[name] = {"a": float(a), "b": float(b), "kind": kind}
        r.line(f"{name:10s} {a:14.6e} {b:14.6e} {(b - a) / a:+10.3e}  {kind}")
    with open(OUT, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1)
    r.save(c.out("checks"))
    return out


if __name__ == "__main__":
    main()
