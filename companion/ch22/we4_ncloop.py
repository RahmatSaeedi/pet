"""WE 22-4 (A): natural circulation in the simple loop (A-426) at 20 kW,
and with the height doubled."""
import math

from scipy import optimize

import common as c
import model as m
from homayoun.report import Report

sl = c.ch22("simple_loop")
H, D, L, K = float(sl["H_m"]), float(sl["D_m"]), float(sl["L_m"]), float(sl["K_sum"])
Tc = float(sl["T_cold_C"])
A = math.pi * D ** 2 / 4
rho, cp, mu = c.water(Tc, "rho"), c.water(Tc, "cp"), c.water(Tc, "mu")


def exact(P, Hh):
    def g(W):
        Th = Tc + P / (W * cp)
        Re = W * D / (A * mu)
        f = 64.0 / Re if Re < 2300 else m.f_blasius(Re)
        return m.G * (rho - c.water(min(Th, 100.0), "rho")) * Hh - \
            (f * L / D + K) * W * W / (2 * rho * A * A)
    return optimize.brentq(g, 1e-5, 50.0, xtol=1e-12)


P = 20e3
beta = c.beta_water(Tc + 7.0)
r = Report()
r.line("WE 22-4: natural circulation in the simple teaching loop, P = 20 kW")
r.kv("beta at about 47 C", beta, ".3e", "1/K")
for Hh in (H, 2 * H):
    f = 0.03
    for it in range(3):
        W = m.nc_flow_turbulent(P, beta, rho, cp, Hh, (f * L / D + K) / A ** 2)
        Re = W * D / (A * mu)
        r.kv(f"H {Hh:.0f} m pass {it+1}: f, W, Re", f"{f:.4f}, {W:.4f}, {Re:.0f}")
        f = m.f_blasius(Re)
    r.kv(f"H {Hh:.0f} m: rise P/(W cp)", P / (W * cp), ".2f", "K")
    r.kv(f"H {Hh:.0f} m: exact balance W", exact(P, Hh), ".4f", "kg/s")
r.kv("ratio of exact flows 2H/H", exact(P, 2 * H) / exact(P, H), ".4f")
r.kv("  2^(1/2.75)", 2 ** (1 / 2.75), ".4f")
r.kv("  2^(1/3)", 2 ** (1 / 3), ".4f")
r.save(c.out("we4_ncloop"))
