"""Independent checks of Chapter 31 (D-928): each pairs a closed form with a
route that differs in method, not only in code.

  ode      Si-31 ingrowth: closed form vs numerical ODE (adaptive RK45)
  fd       ingot radial flux: 1/I0(R/L) vs finite-difference boundary-value problem
  disk     image-plane flux: paraxial 1/(16 (L/D)^2) vs exact disk integral
  lp       allocation: scipy HiGHS vs vertex enumeration (different algorithm)
Output: expected/checks.txt
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import quad, solve_ivp

import common as c
from common import Report, m
import l_d_doping as d
import l_g_alloc as g


# [start: fd]
def ingot_fd(radius, diff_len, n=2000):
    """Solve phi'' + phi'/r - phi/L^2 = 0 on [0, R], phi(R) = 1, phi'(0) = 0
    by central differences on n cells; returns phi(0)."""
    h = radius / n
    r = np.arange(n + 1) * h
    a = np.zeros((n + 1, n + 1))
    b = np.zeros(n + 1)
    a[0, 0], a[0, 1] = -4.0 / h ** 2 - 1.0 / diff_len ** 2, 4.0 / h ** 2   # axis, 2D laplacian
    for i in range(1, n):
        a[i, i - 1] = 1 / h ** 2 - 1 / (2 * h * r[i])
        a[i, i] = -2 / h ** 2 - 1 / diff_len ** 2
        a[i, i + 1] = 1 / h ** 2 + 1 / (2 * h * r[i])
    a[n, n] = 1.0
    b[n] = 1.0
    return float(np.linalg.solve(a, b)[0])
# [end: fd]


def disk_exact(ld):
    """Exact on-axis flux ratio for an isotropic disk source of diameter D at
    distance L: (1/4) L^2 D^2/4 ... evaluated by numerical quadrature."""
    f = lambda rho: 2 * math.pi * rho * ld ** 2 / (ld ** 2 + rho ** 2) ** 2   # L = ld, D = 1
    val, _ = quad(f, 0.0, 0.5)
    return val / (4 * math.pi)


def main():
    s = d.silicon()
    lam = s["lam31"]
    r = s["r"]
    pos = c.position(r["position"])
    n = d.needed_n(r["rho_target_ohm_cm"], r["mobility_cm2_per_Vs"], s["e"])
    e = 1 + s["q0"] / pos["f"]
    rate = s["n30"] * s["s0"] * m.BARN * pos["phi_th"] * e
    t_irr = n / rate
    rep = Report()
    # ---- ode
    def rhs(t, y):
        on = 1.0 if t <= t_irr else 0.0
        return [on * rate - lam * y[0], lam * y[0]]
    sol = solve_ivp(rhs, [0, 26 * 3600.0], [0.0, 0.0], method="RK45", rtol=1e-10,
                    atol=1e-3, dense_output=True, max_step=60.0)
    worst = 0.0
    for tt in (1.5, 2.0, 4.0, 8.0, 16.0, 26.0):
        num = sol.sol(tt * 3600.0)[1] / n
        cf = m.p_fraction_at(lam, t_irr, tt * 3600.0)
        worst = max(worst, abs(num - cf))
        rep.line(f"t = {tt:5.1f} h  closed {cf:.7f}  ODE {num:.7f}")
    rep.kv("largest |closed - ODE|", worst, ".2e")
    rep.line()
    # ---- fd
    l_dif = d.si_diffusion(d.silicon())["l_dif"]   # not a typed copy
    for dia in (10.0, 15.0, 20.0):
        R = dia / 2
        cf = m.ingot_axis_over_surface(R, l_dif)
        fd = ingot_fd(R, l_dif)
        rep.line(f"D = {dia:4.1f} cm  1/I0 {cf:.7f}  finite difference {fd:.7f}  "
                 f"diff {fd - cf:+.2e}")
    rep.line()
    # ---- disk
    for ld in (5.0, 10.0, 50.0, 100.0, 200.0):
        ex, par = disk_exact(ld), m.inlet_to_image(ld)
        rep.line(f"L/D {ld:4.0f} paraxial {par:.6e} exact {ex:.6e} "
                 f"rel {par / ex - 1:+.1e}")
    rep.line()
    # ---- lp
    a = c.reg("allocation")
    y, val, cap, p_av, dn, da = g.build(a, s, c.position("graphite_row"))
    worst = 0.0
    for nb in (0, 1, 2):
        res = g.solve_lp(val, cap, p_av, fixed_beam=nb)
        v2, arg = m.vertices_2d([val["NTD"], val["NAA"]], [[1, 1], [1, 0], [0, 1]],
                                [p_av - nb, cap["NTD"], cap["NAA"]])
        worst = max(worst, abs(-res.fun - nb * val["beam"] - v2))
    rep.kv("largest |HiGHS - vertex enumeration| (value units)", worst, ".2e")
    rep.save("companion/ch31/expected/checks.txt")


if __name__ == "__main__":
    main()
