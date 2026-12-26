"""Worked example 31-2 (A): irradiation time and Si-31 wait for a 50 ohm cm
NTD ingot (10 cm x 40 cm) in a graphite-row position, with a forward check by the resistivity
formula and the sensitivity to the three least certain inputs.
Output: expected/we2_ntd.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m
import l_d_doping as d


# [start: solve]
def schedule(rho_target, mobility, abundance_scale, f, phi, s):
    n_p = d.needed_n(rho_target, mobility, s["e"])
    epi = 1.0 + s["q0"] / f
    fluence = d.thermal_fluence(n_p, s["n30"] * abundance_scale, s["s0"], epi)
    t_irr = fluence / phi
    wait = m.wait_for_residual(s["lam31"], t_irr, 1.0e-3)
    return n_p, fluence, t_irr, wait
# [end: solve]


def main():
    s = d.silicon()
    ex = c.reg("examples")["we2"]
    r = {**s["r"], "rho_target_ohm_cm": ex["rho_target_ohm_cm"]}
    pos = c.position(r["position"])
    rep = Report()
    rep.line("WE 31-2: NTD silicon in %s, target %g ohm cm" % (pos["name"], r["rho_target_ohm_cm"]))
    base = schedule(r["rho_target_ohm_cm"], r["mobility_cm2_per_Vs"], 1.0, pos["f"], pos["phi_th"], s)
    n_p, fl, t_irr, wait = base
    rep.kv("phosphorus needed (per cm3)", n_p, ".4e")
    rep.kv("thermal fluence (n/cm2)", fl, ".4e")
    rep.kv("irradiation time (h)", t_irr / 3600, ".4f")
    rep.kv("wait for Si-31 residual 1e-3 of final P (h)", wait / 3600, ".3f")
    back = m.resistivity(m.p_per_cm3(s["n30"], s["s0"], pos["phi_th"], t_irr,
                                      1 + s["q0"] / pos["f"]), r["mobility_cm2_per_Vs"], s["e"])
    lam = s["lam31"]
    rep.kv("lambda t", lam * t_irr, ".4f")
    rep.kv("Si-31 / final P at EOB", m.si31_fraction_at_eob(lam, t_irr), ".4f")
    vol = math.pi * (ex["diameter_cm"] / 2) ** 2 * ex["length_cm"]
    rep.kv("ingot volume (cm3)", vol, ".1f")
    rep.kv("ingot mass (kg)", vol * s["rho"] / 1000, ".2f")
    rep.kv("Si-31 activity of the ingot at EOB (TBq)",
           lam * n_p * m.si31_fraction_at_eob(lam, t_irr) * vol / 1e12, ".2f")
    q = d.si_diffusion(s)
    rep.kv("axis / surface flux", m.ingot_axis_over_surface(ex["diameter_cm"] / 2, q["l_dif"]), ".4f")
    rep.kv("forward check: resistivity from that time (ohm cm)", back, ".4f")
    rep.line()
    rows = []
    cases = [("mobility +10 %", r["mobility_cm2_per_Vs"] * 1.1, 1.0, pos["f"]),
             ("mobility -10 %", r["mobility_cm2_per_Vs"] * 0.9, 1.0, pos["f"]),
             ("Si-30 at upper CIAAW bound 3.110 %", r["mobility_cm2_per_Vs"], 3.110 / 3.0735, pos["f"]),
             ("Si-30 at lower CIAAW bound 3.037 %", r["mobility_cm2_per_Vs"], 3.037 / 3.0735, pos["f"]),
             ("f = 30 instead of 60", r["mobility_cm2_per_Vs"], 1.0, 30.0),
             ("f = 120 instead of 60", r["mobility_cm2_per_Vs"], 1.0, 120.0)]
    for name, mu, sc, f in cases:
        v = schedule(r["rho_target_ohm_cm"], mu, sc, f, pos["phi_th"], s)
        rows.append([name, v[2] / 3600, (v[2] / t_irr - 1) * 100])
    rep.table(["change", "t_irr h", "change %"], rows, ["s", ".4f", "+.2f"])
    rep.line("change % has base: the irradiation time of the base case")
    rep.save("companion/ch31/expected/we2_ntd.txt")


if __name__ == "__main__":
    main()
