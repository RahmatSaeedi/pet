"""Lessons i, i2: heat of hydration, adiabatic rise, peak temperature in a
lift and the case for staged placement.  Output: expected/l_hydration.txt"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m


def run():
    Hh = c.HYD
    rho_cp = c.RHO_C * c.CP
    dT = m.adiabatic_rise(Hh["heat_kJ_per_kg_cement"], Hh["cement_kg_m3"], c.RHO_C, c.CP)
    a = m.diffusivity(c.K_C, c.RHO_C, c.CP) * 86400.0
    tau = Hh["tau_hydration_d"]
    rep = Report()
    rep.line("Lessons i, i2: mass concrete")
    rep.kv("heat per m3 of concrete (MJ/m3)", Hh["heat_kJ_per_kg_cement"] * Hh["cement_kg_m3"] / 1e3, ".3f")
    rep.kv("volumetric heat capacity rho cp (MJ/m3K)", rho_cp / 1e6, ".4f")
    rep.kv("adiabatic rise at infinity (K)", dT, ".3f")
    rep.kv("diffusivity (m2/day)", a, ".5f")
    rep.line("")
    rep.line("adiabatic rise with age: dT_ad(t) = dT (1 - exp(-t/tau)), tau = %.1f d" % tau)
    for t in (0.5, 1.0, 1.5, 3.0, 7.0, 14.0):
        rep.line(f"  t = {t:5.1f} d: {dT * (1 - math.exp(-t / tau)):7.3f} K")
    rep.line("")
    rep.line("adiabatic heating rate dT/dtau = (dT_inf/tau) exp(-t/tau) in K/day")
    for t in (0.5, 1.0, 1.5, 3.0, 7.0):
        rep.line(f"  t = {t:5.1f} d: {dT / tau * math.exp(-t / tau):8.3f} K/d")
    rep.kv("initial volumetric rate Q C / tau (W/m3)",
           Hh["heat_kJ_per_kg_cement"] * 1e3 * Hh["cement_kg_m3"] / (tau * 86400.0), ".2f")
    rep.line("")
    rep.line("fixed-face slab (both faces at the placing temperature): lower bound")
    rep.line("H (m)  peak rise K  at (d)  / adiabatic   t_c=H2/(pi2 a) (d)")
    for H in (0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 6.0):
        pk, tp = m.peak_midplane(H, a, dT, tau)
        rep.line(f"{H:5.1f}  {pk:10.3f}  {tp:6.2f}  {pk / dT:9.4f}  {H ** 2 / (math.pi ** 2 * a):12.3f}")
    rep.line("")
    H = 2.0
    pk_s, tp_s = m.peak_midplane(H, a, dT, tau)
    rep.line("independent route for H = %.1f m: explicit finite differences" % H)
    res = []
    for nx in (10, 20, 40):
        ts, mid = m.slab_fd(H, a, dT, tau, 12.0, nx)
        i = int(np.argmax(mid))
        res.append((nx, float(mid[i]), float(ts[i])))
        rep.line(f"  nx {nx:3d}: peak {mid[i]:8.4f} K at {ts[i]:6.3f} d")
    d1, d2 = res[0][1] - res[1][1], res[1][1] - res[2][1]
    r = d1 / d2
    est = d2 / (r - 1.0)
    rep.kv("  convergence ratio r", r, ".3f")
    rep.kv("  Richardson error estimate, finest (K)", est, ".2e")
    rep.kv("  series minus finest grid (K)", pk_s - res[-1][1], ".2e")
    rep.line("")
    rep.line("film-cooled faces (hf W/m2K) and adiabatic bound, H = 2 m, FD nx = 40")
    for hf in (5.0, 10.0, 50.0):
        ts, mid, face = m.slab_fd_robin(H, a, dT, tau, 12.0, hf, rho_cp, 40)
        i = int(np.argmax(mid))
        rep.line(f"  hf {hf:5.1f}: core {mid[i]:7.3f} K at {ts[i]:5.2f} d, "
                 f"face {face[i]:6.3f}, diff {mid[i] - face[i]:6.3f}")
    rep.kv("  adiabatic bound (peak at 12 d) (K)", dT * (1 - math.exp(-12.0 / tau)), ".3f")
    rep.line("  convergence of hf = 10 case at the peak:")
    pr = []
    for nx in (10, 20, 40):
        ts, mid, face = m.slab_fd_robin(H, a, dT, tau, 12.0, 10.0, rho_cp, nx)
        pr.append(float(mid.max()))
        rep.line(f"    nx {nx:3d}: {pr[-1]:8.4f} K")
    rr = (pr[0] - pr[1]) / (pr[1] - pr[2])
    rep.kv("    r", rr, ".3f")
    rep.kv("    Richardson estimate (K)", (pr[1] - pr[2]) / (rr - 1.0), ".2e")
    rep.line("")
    rep.line("staging: one 3 m pour against lifts, each cooling through both faces")
    rep.line("(fixed-face model: the next lift waits until the one below has cooled)")
    for H in (3.0, 1.5, 1.0, 0.75):
        pk, tp = m.peak_midplane(H, a, dT, tau)
        # time for midplane excess to fall to 25 % of its peak
        t = tp
        while m.slab_series(0.5, t, H, a, dT, tau) > 0.25 * pk:
            t += 0.01
        rep.line(f"  lift {H:4.2f} m: peak {pk:7.3f} K at {tp:5.2f} d, falls to 25 % at {t:6.2f} d")
    rep.line("")
    rep.line("restrained cooling from the peak back to the placing temperature")
    E_eff = c.E_PA * c.MECH["creep_factor"]
    for H in (3.0, 1.0):
        pk, _ = m.peak_midplane(H, a, dT, tau)
        for Rr in (0.3, 0.6, 1.0):
            s = Rr * E_eff * c.ALPHA * pk
            rep.line(f"  lift {H:3.1f} m, restraint {Rr:3.1f}: tension {s / 1e6:6.3f} MPa, x f_ct {s / c.FCT:6.3f}")
    rep.save("companion/ch46/expected/l_hydration.txt")


if __name__ == "__main__":
    run()
