"""Lesson c: the bare reactor in two groups. The two roots of the
characteristic equation at k = 1 (mu^2 > 0 and -nu^2 < 0), the thermal-to-
fast amplitude of each mode, and the bare critical sizes of fresh fuel:
slab, sphere, cylinder with H = D, and a cylinder of the HRR extrapolated
height. Finally k(B^2) of the bare cylinder of radius 22.72 cm.
"""
from __future__ import annotations

import math

from common import data, fuel, height_ext, model
from homayoun.report import Report


# [start: solve]
def solve():
    f = fuel("bu0")
    mu2, nu2 = model.bucklings(f, 1.0)
    s_mu = model.coupling(f, mu2)
    s_nu = model.coupling(f, -nu2)
    sizes = model.bare_sizes(mu2)
    r_hrr = model.cylinder_radius(mu2, height_ext())
    r_core = data.reg("hrr.fuel_trap_radius_cm")
    b2_core = model.cylinder_buckling(r_core, height_ext())
    k_core = model.k_bare(f, b2_core)
    return dict(mu2=mu2, nu2=nu2, s_mu=s_mu, s_nu=s_nu, sizes=sizes,
                h_ext=height_ext(), r_hrr=r_hrr, r_core=r_core,
                b2_core=b2_core, k_core=k_core)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Fresh LEU fuel (EIR row 0 %), bare reactor, k = 1")
    r.kv("mu^2 (critical buckling)", s["mu2"], ".6f", "cm^-2")
    r.kv("nu^2 (exponential root)", s["nu2"], ".5f", "cm^-2")
    r.kv("1/nu (decay length)", 1 / math.sqrt(s["nu2"]), ".3f", "cm")
    r.kv("phi2/phi1 of the mu mode", s["s_mu"], ".4f")
    r.kv("phi2/phi1 of the nu mode", s["s_nu"], ".4f")
    r.line()
    r.line("Bare critical sizes (zero flux at the surface)")
    r.kv("slab thickness", s["sizes"]["slab"], ".2f", "cm")
    r.kv("sphere radius", s["sizes"]["sphere"], ".2f", "cm")
    r.kv("cylinder H = D, radius", s["sizes"]["cyl_h_eq_d"], ".2f", "cm")
    r.kv("cylinder, H_ext", s["h_ext"], ".1f", "cm")
    r.kv("  its critical radius", s["r_hrr"], ".2f", "cm")
    r.line()
    r.kv("bare cylinder R = 22.72 cm: B^2", s["b2_core"], ".6f", "cm^-2")
    r.kv("  k (two-group)", s["k_core"], ".5f")
    r.save("companion/ch10/expected/bare_roots.txt")


if __name__ == "__main__":
    main()
