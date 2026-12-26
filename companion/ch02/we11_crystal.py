"""WE 2-11 (A): crystal choice -- LSO or BGO in the same ring geometry.

Single-photon efficiency eps = eta x (1 - e^{-mu t}); eta (active-crystal
share x energy-window acceptance) is backed out from the Vision and kept the
same for BGO (A-032, a teaching simplification). Sensitivity for the 70-cm
line source s = 1000 b eps^2 f_line (eq-ch02-sensitivity), f_line of the
26.1-cm scanner (eq-ch02-line-mean). Also: the BGO length with the same
interaction probability as 20 mm LSO, and the light-yield and decay-time
ratios (LBNL library, tag b). The time stamp comes from the first light, so the
relative timing jitter follows 1/sqrt(light per nanosecond), not
1/sqrt(total light).
"""
from __future__ import annotations

import math

import inputs
import model
import photons
from inputs import data
from homayoun.report import Report


# [start: solve]
def solve():
    eta = data.reg("teach02.window_acceptance")
    b = inputs.beta_plus("F-18")
    d_ring = data.reg("pet_scanners.vision_ring_cm")
    f_line = model.line_source_mean_closed(70.0, 26.1, d_ring)
    _, _, mu_l = photons.crystal_mu(photons.LSO,
                                    data.reg("pet_materials.density_LSO"))
    _, _, mu_b = photons.crystal_mu(photons.BGO,
                                    data.reg("pet_materials.density_BGO"))
    rows = []
    for t_mm in (10, 15, 20, 25, 30):
        e_l = eta * model.interaction_probability(mu_l, t_mm / 10)
        e_b = eta * model.interaction_probability(mu_b, t_mm / 10)
        rows.append([t_mm, e_l, e_b,
                     model.sensitivity_cps_per_kBq(b, e_l, f_line),
                     model.sensitivity_cps_per_kBq(b, e_b, f_line)])
    t_equal = 20.0 * mu_l / mu_b                 # mm, same mu*l_x as 20 mm LSO
    return eta, f_line, mu_l, mu_b, rows, t_equal
# [end: solve]


def main():
    eta, f_line, mu_l, mu_b, rows, t_equal = solve()
    r = Report()
    r.kv("eta (window x active share)", eta, ".2f")
    r.kv("f_line, 26.1-cm scanner", f_line, ".4f")
    r.kv("mu LSO / BGO", f"{mu_l:.4f} / {mu_b:.4f}", "", "1/cm")
    r.line()
    r.table(["t mm", "eps LSO", "eps BGO", "s LSO", "s BGO"], rows,
            ["d", ".3f", ".3f", ".1f", ".1f"])
    r.line("s in cps/kBq for the 70-cm line source (model)")
    r.line()
    s20 = rows[2]
    r.kv("s ratio BGO / LSO at 20 mm", s20[4] / s20[3], ".3f")
    r.kv("BGO length equal to 20 mm LSO", t_equal, ".2f", "mm")
    ly = data.reg("pet_materials.light_yield_per_MeV")
    tau = data.reg("pet_materials.decay_time_ns")
    r.kv("light yield LSO / BGO", ly["LSO"] / ly["BGO"], ".2f")
    r.kv("decay time BGO / LSO", tau["BGO"] / tau["LSO"], ".2f")
    r.kv("photons per 511 keV, LSO / BGO",
         f"{0.511 * ly['LSO']:.0f} / {0.511 * ly['BGO']:.0f}")
    first = ly["LSO"] / ly["BGO"] * tau["BGO"] / tau["LSO"]
    r.kv("light per nanosecond at the start, LSO / BGO", first, ".1f")
    r.kv("relative timing jitter, BGO (LSO = 1)", math.sqrt(first), ".1f")
    r.save("companion/ch02/expected/we11_crystal.txt")


if __name__ == "__main__":
    main()
