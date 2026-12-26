"""Lesson j-failure: how the error of one-group diffusion grows as a bare
slab gets small in mean free paths. One-speed slab, isotropic scattering,
c secondaries per collision; the critical half-thickness by S_N (double-
Gauss S16, 200 cells) against diffusion with d = 0.7104 mfp, and the
exact infinite-medium buckling against the diffusion one. LA-13511 case Ua (c = 1.3) is the check row."""
from __future__ import annotations

import math

from common import element, la13511, moderator, sn
from homayoun.report import Report
import lib_j

C_LIST = [1.02, 1.05, 1.1, 1.2, 1.3, 1.5, 2.0]


# [start: solve]
def solve():
    rows = []
    for c in C_LIST:
        exact = lib_j.transport_half_thickness(c, sn)
        dif = lib_j.diffusion_half_thickness(c)
        b_tr = lib_j.transport_buckling(c)
        b_df = (3.0 * (c - 1.0)) ** 0.5
        d_eff = math.pi / (2.0 * b_tr) - exact
        rows.append((c, exact, dif, dif / exact - 1, b_tr, b_df, d_eff))
    return rows


def absorbers():
    """Water (one-speed equivalent of Lamarsh Table 5.2) and cadmium
    (Table II.3): exact and diffusion relaxation lengths in cm."""
    w = moderator("H2O")
    st_w = 1.0 / (3.0 * w["D_cm"])
    cd = element("Cd")
    st_c = cd["N"] * (cd["sigma_a"] + cd["sigma_s"])
    out = []
    for name, st, sa in (("H2O", st_w, w["sigma_a_cm"]),
                         ("Cd", st_c, cd["N"] * cd["sigma_a"])):
        c = 1.0 - sa / st
        k_tr = lib_j.transport_kappa(c)
        k_df = (3.0 * (1.0 - c)) ** 0.5
        out.append((name, c, 1.0 / (k_tr * st), 1.0 / (k_df * st)))
    return out
# [end: solve]


def main():
    rows = solve()
    b = la13511("Ua")
    r = Report()
    r.line("Critical half-thickness of a bare one-speed slab (mfp)")
    r.table(["c", "S_N", "diffusion", "rel err", "B tr", "B diff",
             "d eff"], [list(x) for x in rows],
            [".2f", ".4f", ".4f", "+.4f", ".4f", ".4f", ".4f"])
    r.line("B tr: root of c arctan(B)/B = 1; B diff = sqrt(3(c-1));")
    r.line("d eff = pi/(2 B tr) - S_N half-thickness (all in mfp)")
    r.kv("LA-13511 Ua (c = 1.30), rc in mfp", b["rc_slab"] * b["sigma_t"],
         ".4f")
    r.line()
    r.line("Relaxation length of a non-multiplying medium (cm)")
    r.table(["medium", "c", "exact", "diffusion L"],
            [list(x) for x in absorbers()], ["s", ".5f", ".4f", ".4f"])
    r.save("companion/ch07/expected/lesson_j_size.txt")


if __name__ == "__main__":
    main()
