"""WE 10-1 (A): the two-group reflected slab.

Fresh LEU fuel slab reflected by water of the benchmark width (24.3 cm) on
both faces, transverse leakage from the benchmark height. (1) The critical
half-thickness from the 4x4 determinant at k = 1; (2) the k of a slab of
half-thickness 15 cm, analytic and by the finite-volume solver; (3) the
fluxes at the interface and the thermal peak in the reflector.
"""
from __future__ import annotations

import math

import numpy as np

from slabcase import mats, thickness, test_halfwidth
from common import data, fuel, model, water
from homayoun.report import Report


# [start: solve]
def solve():
    f, refl = mats()
    w = refl["water"]
    t = thickness()
    mu2, nu2 = model.bucklings(f, 1.0)
    a_bare = math.pi / (2 * math.sqrt(mu2))
    a_c = model.slab_critical_halfwidth(f, w, t)
    a = test_halfwidth()
    k_an = model.slab_k(f, w, a, t)
    sol = model.fd_solve([(f, a), (w, t)], "slab", 0.05, 0.0, "zero",
                         data.reg("ch10.tol_k"))
    x = np.linspace(0.0, a + t, 4001)
    p1, p2 = model.slab_fluxes(f, w, a, t, x, k_an)
    amp = model.slab_amplitudes(f, w, a, t, k_an)
    x_pk, p2_pk = model.peak_position(x, p2, a)
    f0, w0 = fuel("bu0"), water()          # without transverse leakage
    a_c0 = model.slab_critical_halfwidth(f0, w0, t)
    w_hi = model.replace(w, D2=w.D2 * 1.05)
    w_ab = model.replace(w, Sa2=w.Sa2 * 1.05)
    sens = (a_c0, model.slab_critical_halfwidth(f, w_hi, t),
            model.slab_critical_halfwidth(f, w_ab, t))
    return dict(sens=sens, mu2=mu2, nu2=nu2, a_bare=a_bare, a_c=a_c, a=a, t=t,
                k_an=k_an, k_fd=sol.k, p1_a=amp["phi1_a"],
                p2_a=amp["phi2_a"],
                p2_0=p2[0], x_pk=x_pk, p2_pk=p2_pk)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Fresh LEU slab, water reflector 24.3 cm each side, B_z^2 included")
    r.kv("mu^2 at k = 1", s["mu2"], ".6f", "cm^-2")
    r.kv("nu^2 at k = 1", s["nu2"], ".5f", "cm^-2")
    r.kv("bare critical half-thickness", s["a_bare"], ".3f", "cm")
    r.kv("reflected critical half-thick.", s["a_c"], ".3f", "cm")
    r.kv("reflector savings", s["a_bare"] - s["a_c"], ".3f", "cm")
    r.line()
    r.line(f"Slab of half-thickness a = {s['a']:.1f} cm (fluxes: phi1(0) = 1)")
    r.kv("k analytic (determinant)", s["k_an"], ".6f")
    r.kv("k finite volume, h = 0.05 cm", s["k_fd"], ".6f")
    r.kv("difference", s["k_fd"] - s["k_an"], ".2e")
    r.kv("phi2(0) / phi1(0)", s["p2_0"], ".4f")
    r.kv("phi1 at the interface", s["p1_a"], ".4f")
    r.kv("phi2 at the interface", s["p2_a"], ".4f")
    r.kv("thermal peak in reflector at x", s["x_pk"], ".2f", "cm")
    r.kv("  i.e. beyond the interface by", s["x_pk"] - s["a"], ".2f", "cm")
    r.kv("  thermal peak / phi2(0)", s["p2_pk"] / s["p2_0"], ".4f")
    r.line()
    r.line("Sensitivity of the reflected critical half-thickness (cm)")
    r.kv("no transverse leakage", s["sens"][0], ".3f")
    r.kv("water D2 x 1.05", s["sens"][1], ".3f")
    r.kv("water Sa2 x 1.05", s["sens"][2], ".3f")
    r.save("companion/ch10/expected/we1_slab.txt")


if __name__ == "__main__":
    main()
