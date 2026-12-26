"""Lesson g-slab: the critical bare slab of the Lamarsh Example 6.8
mixture (U-235 in graphite, 2e-4 g/cm3): critical size, its spatial modes,
their multiplication factors k_n and growth constants omega_n (one group,
no delayed neutrons). Writes the mode shapes for fig-ch07-g-modes."""
from __future__ import annotations

import math

from common import data, lamarsh_example, lamarsh_u_graphite, model
from homayoun.report import Report, write_csv
import lib_g

# mean speed of the Maxwellian, the partner of Maxwell-averaged constants
V_CM_S = data.nuclear()["neutron_xs"]["conventions"]["v0_m_per_s"]["value"] \
    * 100.0 / model.maxwell_factor()


# [start: solve]
def solve():
    c = lamarsh_u_graphite(lamarsh_example("ex6_8")["rho_U235"])
    bm2 = model.material_buckling(c["kinf"], c["L2"])
    a_ext = math.pi / math.sqrt(bm2)              # critical extrapolated size
    d = model.extrapolation_distance(c["D"])
    modes = []
    for n in (1, 2, 3, 4):
        bn2 = (n * math.pi / a_ext) ** 2
        k_n = lib_g.slab_mode_k(c["kinf"], c["L2"], a_ext, n)
        alpha = lib_g.mode_rate(V_CM_S, c["D"], c["sa"], c["nusf"], a_ext, n)
        modes.append((n, bn2, k_n, alpha))
    return c, bm2, a_ext, d, modes
# [end: solve]


def main():
    c, bm2, a_ext, d, modes = solve()
    r = Report()
    r.kv("D (graphite, dilute fuel)", c["D"], ".3f", "cm")
    r.kv("Sigma_a", c["sa"], ".4e", "1/cm")
    r.kv("nu Sigma_f", c["nusf"], ".4e", "1/cm")
    r.kv("k_inf", c["kinf"], ".4f")
    r.kv("L^2", c["L2"], ".1f", "cm2")
    r.kv("B_m^2 = (k_inf - 1)/L^2", bm2, ".4e", "1/cm2")
    r.kv("critical a~ = pi / B_m", a_ext, ".1f", "cm")
    r.kv("extrapolation distance d", d, ".3f", "cm")
    r.kv("critical physical a = a~ - 2d", a_ext - 2 * d, ".1f", "cm")
    r.line()
    r.line("Modes of the critical slab (mean speed vbar, no delayed neutrons)")
    r.table(["n", "B_n2 1/cm2", "k_n", "omega_n 1/s", "e-fold time s"],
            [[n, b2, k, a, (f"{1 / abs(a):.4f}" if abs(a) > 1e-6 else "-")]
             for n, b2, k, a in modes],
            ["d", ".4e", ".5f", ".2f", "s"])
    r.save("companion/ch07/expected/lesson_g_modes.txt")
    rows = []
    for i in range(201):
        u = -0.5 + i / 200.0
        rows.append([u, math.cos(math.pi * u), math.sin(2 * math.pi * u),
                     math.cos(3 * math.pi * u)])
    write_csv("diagrams/data/ch07-g-modes.csv", ["u", "m1", "m2", "m3"], rows)


if __name__ == "__main__":
    main()
