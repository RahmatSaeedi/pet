"""Lesson e: through-thickness temperature of a wall, steady and transient,
and the self-equilibrated stress it makes.  Output: expected/l_conduction.txt"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import Report, m


def transient(xi, tau_s, t, a):
    s = 0.0
    for n in range(1, 400):
        s += 2.0 / (n * math.pi) * math.sin(n * math.pi * xi) * math.exp(-a * (n * math.pi / t) ** 2 * tau_s)
    return (1.0 - xi) - s


def run():
    t = c.POOL["wall_thickness_m"]
    Tw, Ta = c.TEMPS["water_C"], c.TEMPS["ambient_C"]
    a = m.diffusivity(c.K_C, c.RHO_C, c.CP)
    rep = Report()
    rep.line("Lesson e: wall of thickness %.2f m, faces %.0f and %.0f degC" % (t, Tw, Ta))
    rep.kv("diffusivity a = k/(rho cp) (m2/s)", a, ".4e")
    rep.kv("a (m2/day)", a * 86400, ".5f")
    rep.kv("heat flux k dT/t (W/m2)", c.K_C * (Tw - Ta) / t, ".3f")
    tc = t ** 2 / (math.pi ** 2 * a)
    rep.kv("slowest-mode time t^2/(pi^2 a) (day)", tc / 86400, ".3f")
    rep.line("")
    rep.line("slowest-mode time against the thickness (a fixed)")
    for tt in (0.75, 1.5, 3.0):
        rep.line(f"  t {tt:4.2f} m: tau_1 {tt ** 2 / (math.pi ** 2 * a) / 86400:8.3f} day, "
                 f"30 days = {30 * 86400 / (tt ** 2 / (math.pi ** 2 * a)):6.2f} tau_1")
    rep.line("")
    rep.line("transient after a step of the inner face: T(x, time) in degC")
    xs = [0.0, 0.25, 0.5, 0.75, 1.0]
    rep.line("x/t        " + "  ".join(f"{x:6.2f}" for x in xs))
    for label, days in (("1 day", 1), ("3 day", 3), ("7 day", 7), ("30 day", 30), ("90 day", 90)):
        row = [Ta + (Tw - Ta) * transient(x, days * 86400.0, t, a) for x in xs]
        rep.line(f"{label:<10}" + "  ".join(f"{v:6.2f}" for v in row))
    rep.line("steady    " + "  ".join(f"{Tw + (Ta - Tw) * x:6.2f}" for x in xs))
    rep.line("")
    rep.line("surface stress with the CURVATURE PREVENTED, sigma = -E' alpha (T - Tbar)")
    rep.line("(E' = E/(1-nu), effective modulus x creep factor %.2f)" % c.MECH["creep_factor"])
    x = np.linspace(0.0, t, 601)
    Ep = c.E_PA * c.MECH["creep_factor"]
    for label, days in (("1 day", 1), ("3 day", 3), ("7 day", 7), ("30 day", 30), ("steady", None)):
        if days is None:
            T = Tw + (Ta - Tw) * x / t
        else:
            T = np.array([Ta + (Tw - Ta) * transient(xx / t, days * 86400.0, t, a) for xx in x])
        sr = m.thermal_stress_bending_restrained(x, T, Ep, c.NU, c.ALPHA)
        sf = m.thermal_stress_free(x, T, Ep, c.NU, c.ALPHA)
        rep.line(f"{label:<8} inner {sr[0] / 1e6:7.3f}  outer {sr[-1] / 1e6:7.3f}  "
                 f"free-plate inner {sf[0] / 1e6:7.3f} MPa")
    rep.line("")
    rep.line("check of the stress code on a parabola T = Theta (xi - 1/2)^2 (closed form)")
    theta = 10.0
    xs2 = np.linspace(0.0, t, 2001)
    Tq = theta * (xs2 / t - 0.5) ** 2
    sq = m.thermal_stress_free(xs2, Tq, Ep, c.NU, c.ALPHA)
    E1 = Ep / (1.0 - c.NU) * c.ALPHA * theta
    rep.kv("face stress numeric (MPa)", sq[0] / 1e6, ".5f")
    rep.kv("face stress closed form -E'a Theta/6 (MPa)", -E1 / 6 / 1e6, ".5f")
    rep.kv("centre stress numeric (MPa)", sq[len(sq) // 2] / 1e6, ".5f")
    rep.kv("centre stress closed form E'a Theta/12 (MPa)", E1 / 12 / 1e6, ".5f")
    rep.kv("net force of the stress (N/m)", float(np.trapezoid(sq, xs2)), ".3e")
    rep.line("")
    rep.line("clamped steady stress against the creep factor and the face dT")
    for cf in (0.5, 1.0):
        s_ = m.thermal_stress_bending_restrained(x, Tw + (Ta - Tw) * x / t,
                                                 c.E_PA * cf, c.NU, c.ALPHA)
        rep.line(f"  creep factor {cf:3.1f}: inner {s_[0] / 1e6:7.3f}  outer {s_[-1] / 1e6:7.3f} MPa")
    for dT2 in (9.0, 18.0, 36.0):
        T2 = Ta + dT2 - dT2 * x / t
        s_ = m.thermal_stress_bending_restrained(x, T2, Ep, c.NU, c.ALPHA)
        rep.line(f"  face dT {dT2:4.1f} K: outer {s_[-1] / 1e6:7.3f} MPa  ratio to f_ct {s_[-1] / c.FCT:6.3f}")
    rep.save("companion/ch46/expected/l_conduction.txt")


if __name__ == "__main__":
    run()
