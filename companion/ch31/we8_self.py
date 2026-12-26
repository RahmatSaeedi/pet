"""Worked example 31-8 (A): the thickest iron plate that keeps an uncorrected
thermal self-shielding bias within 2 percent of a 0.05 cm standard of the
same iron (absorption only), and what the scattering closure of Chapter 26
changes at that thickness. Output: expected/we8_self.txt
"""
from __future__ import annotations

from scipy.optimize import brentq

import common as c
from common import Report, data
import l_h_extra as h


# [start: solve]
def thickest_plate(sigma_a, t_std, tol):
    """Plate thickness (cm) with G_s/G_std - 1 = -tol, absorption only."""
    g_target = (1 - tol) * h.slab_g(sigma_a * t_std)
    tau = brentq(lambda x: h.slab_g(x) - g_target, 1e-6, 5.0)
    return tau / sigma_a
# [end: solve]


def main():
    n_a = data.constant("NA_per_mol")
    rho = c.reg("interference")["density_fe"]
    s_a = rho * n_a / c.aw("Fe") * c.xs_el("Fe", "sigma_a") * 1e-24
    s_s = rho * n_a / c.aw("Fe") * c.xs_el("Fe", "sigma_s_bound") * 1e-24
    t_std = 0.05
    rep = Report()
    rep.line("WE 31-8: thickest iron plate for a 2 percent uncorrected bias")
    rep.kv("Sigma_a of iron (1/cm)", s_a, ".5f")
    rep.kv("Sigma_s of iron (1/cm)", s_s, ".4f")
    rep.kv("G of the 0.05 cm standard", h.slab_g(s_a * t_std), ".5f")
    t = thickest_plate(s_a, t_std, 0.02)
    rep.kv("thickest plate, absorption only (cm)", t, ".4f")
    rep.kv("tau of that plate", s_a * t, ".5f")
    rep.kv("G of that plate", h.slab_g(s_a * t), ".5f")
    gs = h.slab_g_scat(t, s_a, s_s)
    gstd = h.slab_g_scat(t_std, s_a, s_s)
    rep.kv("G of that plate, scattering closure", gs, ".5f")
    rep.kv("bias vs standard, scattering closure %", (gs / gstd - 1) * 100,
           "+.3f")
    rep.line()
    rows = []
    for tol in (0.01, 0.02, 0.05):
        rows.append([tol * 100, thickest_plate(s_a, t_std, tol)])
    rep.table(["bias limit %", "plate cm"], rows, [".0f", ".4f"])
    rep.line("base of the bias: response of the 0.05 cm standard")
    rep.save("companion/ch31/expected/we8_self.txt")


if __name__ == "__main__":
    main()
