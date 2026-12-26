"""WE 34-17 ... 34-19: lessons j6-j8 on new inputs.
Outputs: expected/we17.txt, we18.txt, we19.txt"""
from __future__ import annotations

import math

import common as c
import l_suite as ls
from common import Report, m


def we17():
    rep = Report()
    rep.line("WE 34-17: syringe shield, lead against tungsten, B = 0.05")
    bt = 0.05
    rep.line("material  mu 1/cm  rho   x mm    kg/m2")
    for mat in ("Pb", "W"):
        mu, rho = m.mu_lin(mat), m.density(mat)
        x = math.log(1 / bt) / mu * 10
        rep.line(f"{mat:8s} {mu:8.4f} {rho:6.2f} {x:7.2f} {rho * x:8.1f}")
    xp = math.log(1 / bt) / m.mu_lin("Pb") * 10
    xw = math.log(1 / bt) / m.mu_lin("W") * 10
    rep.kv("W thickness / Pb thickness", xw / xp, ".3f")
    rep.kv("W mass / Pb mass", xw * m.density("W") / (xp * m.density("Pb")), ".3f")
    rep.line("tube round a syringe, inner radius r: grams per cm of length, Pb / W")
    for r in (0.5, 1.0, 2.0):
        g = [math.pi * ((r + x / 10) ** 2 - r * r) * m.density(k) for x, k in ((xp, "Pb"), (xw, "W"))]
        rep.line(f"r = {r:3.1f} cm: {g[0]:7.1f} {g[1]:7.1f}")
    rep.save("companion/ch34/expected/we17.txt")


def we18():
    rep = Report()
    rep.line("WE 34-18: three proposals at once, slopes against slab MC")
    mu = m.mu_lin("Pb")
    d1 = ls.annual_unshielded_mSv(750)
    bt = c.P_B * 2.5 ** 2 / d1
    xm = c.mc_x(bt, "Pb") * 10
    # (a) T 1 -> 0.5, (b) d 2.5 -> 2.8 m, (c) workload +10 %
    dxn = (-math.log(2) - 2 * math.log(2.8 / 2.5) + math.log(1.1)) / mu * 10
    # B = P d^2 / (T U D1): T halves -> x2 ; d up -> (2.8/2.5)^2 ; workload +10 % -> /1.1
    bn = bt * (2.0) * (2.8 / 2.5) ** 2 / 1.1
    xmn = c.mc_x(bn, "Pb") * 10
    rep.kv("base slab MC (mm)", xm, ".2f")
    rep.kv("sum of narrow slopes (mm)", dxn, ".2f")
    rep.kv("new B", bn, ".5f")
    rep.kv("slab MC at new B (mm)", xmn, ".2f")
    rep.kv("slab MC change (mm)", xmn - xm, ".2f")
    rep.kv("slope sum / slab MC change", dxn / (xmn - xm), ".3f")
    rep.save("companion/ch34/expected/we18.txt")


def we19():
    rep = Report()
    rep.line("WE 34-19: how the route spread depends on B (lead)")
    mu = m.mu_lin("Pb")
    rep.line("B target   narrow    MC   TG-108  T/N-1 (%)  MC/N-1 (%)")
    for bt in (0.3, 0.1, 0.04652, 0.01, 0.002):
        xn = m.narrow_x(bt, "Pb") * 10
        xm = c.mc_x(bt, "Pb") * 10
        xa = c.archer_x(bt, "Pb") * 10
        rep.line(f"{bt:8.5f} {xn:8.2f} {xm:7.2f} {xa:8.2f} {(xa / xn - 1) * 100:9.1f} "
                 f"{(xm / xn - 1) * 100:10.1f}")
    rep.save("companion/ch34/expected/we19.txt")


def we20():
    import l_vault as lv
    cs, _, q = lv.source()
    rep = Report()
    rep.line("WE 34-20: rounding a vault wall to whole pours (P_B, T = 1)")
    t0 = lv.wall_thickness(q, cs, c.P_B, 1.0)
    rep.kv("computed thickness (cm)", t0, ".1f")
    rep.line("built cm   annual mSv   share of P_B   cm per decade")
    hrs = cs["beam_hours_per_year"]
    for t in (t0, 230.0, 235.0, 240.0, 250.0):
        h = m.vault_dose_rate_mSv_h(q, cs["h_pSv_cm2"], cs["r_in_m"], t, cs["lambda_cm"])
        rep.line(f"{t:7.1f} {h * hrs:12.4f} {h * hrs / c.P_B:12.3f} "
                 f"{cs['lambda_cm'] * math.log(10):12.1f}")
    rep.kv("exp(-10/lambda): margin of 10 cm extra", math.exp(-10 / cs["lambda_cm"]), ".3f")
    rep.save("companion/ch34/expected/we20.txt")


if __name__ == "__main__":
    we17(); we18(); we19(); we20()
