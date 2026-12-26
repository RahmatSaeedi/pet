"""Lesson b-carrier: order-of-magnitude estimate of the Lu-177 atom fraction
at the end of a short irradiation of NATURAL lutetium in the HRR flux trap.

Linear estimate theta0 = x176 g sigma0 phi_W t_irr, phi_W = n v0 as in WE 3-13 (sigma phi t << 1, no
burn-up, no epithermal capture), then the same with Lu-177 decay during the
irradiation: x176 R (1 - exp(-lambda t)) / lambda. Chapter 25 does the
activation properly (Westcott convention, resonance integral, burn-up).
"""
from __future__ import annotations

import math

from common import data, model
from homayoun.report import Report


# [start: solve]
def solve():
    lu = data.nuclear()["neutron_xs"]["nuclides"]["Lu-176"]
    s0 = lu["sigma_g"]["value"] * 1e-24                  # cm2
    g = lu["g_g"]["value"]
    phi = data.reg("hrr_anl.flux_leu_bol")[4]            # trap average
    x = data.abundance("Lu-176")
    t = data.reg("receptor.lu_irradiation_d") * 86400.0
    phi_w = math.sqrt(math.pi) / 2.0 * phi              # Westcott n v0 (WE 3-13)
    rate = g * s0 * phi_w                                # per Lu-176 atom, 1/s
    lam = model.LN2 / data.half_life("Lu-177", "s")
    lin = x * rate * t
    dec = x * rate * (1.0 - math.exp(-lam * t)) / lam
    me = data.nuclear()["mass_excess"]["Lu-177"]["value"] / 1000.0
    a_max = model.max_specific_activity(data.half_life("Lu-177", "s"),
                                        model.molar_mass(177, me))
    return x, s0 / 1e-24, g, phi_w, rate, rate * t, lam * t, lin, dec, a_max
# [end: solve]


def main():
    x, s0, g, phi, rate, rt, lt, lin, dec, a_max = solve()
    r = Report()
    r.line("Natural Lu, one day in the HRR trap (order of magnitude)")
    r.kv("Lu-176 atom fraction x", x, ".5f")
    r.kv("sigma0 (b), Westcott g", f"{s0:.0f}, {g:.3f}")
    r.kv("Westcott flux n v0 (trap average)", phi, ".4e", "n/(cm2 s)")
    r.kv("capture rate per Lu-176 atom", rate, ".4e", "1/s")
    r.kv("sigma phi t (must be << 1)", rt, ".4f")
    r.kv("lambda t of Lu-177", lt, ".4f")
    r.kv("theta0, linear", lin, ".3e")
    r.kv("theta0, with decay in irradiation", dec, ".3e")
    r.kv("specific activity at EOB", a_max * dec / 1e12, ".2f", "TBq/g")
    r.save("companion/ch05/expected/theta0.txt")


if __name__ == "__main__":
    main()
