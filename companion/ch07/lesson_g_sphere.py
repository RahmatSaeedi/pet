"""Lesson g-sphere: the bare sphere of Lamarsh Example 6.3 (Pu-239 and
sodium, one-group fast constants of Lamarsh Table 6.1), step by step as in
the hand calculation, and the centre limit sin(Br)/r -> B."""
from __future__ import annotations

import math

from common import dd, lamarsh_example, lamarsh_u_graphite, model
from homayoun.report import Report
import lib_g


# [start: solve]
def solve():
    t = dd()["one_group_fast"]
    e = lamarsh_example("ex6_3")
    npu, nna = e["N_Pu239"], e["N_Na"]
    pu, na = t["Pu-239"], t["Na"]
    s_a = npu * pu["sigma_a"] + nna * na["sigma_a"]
    nusf = npu * pu["nu"] * pu["sigma_f"]
    s_tr = npu * pu["sigma_tr"] + nna * na["sigma_tr"]
    d = model.diffusion_coefficient(s_tr)
    kinf = nusf / s_a
    l2 = d / s_a
    bm2 = model.material_buckling(kinf, l2)
    r_ext = math.pi / math.sqrt(bm2)
    dx = model.extrapolation_distance(d)
    return dict(s_a=s_a, nusf=nusf, s_tr=s_tr, d=d, kinf=kinf, l2=l2,
                bm2=bm2, r_ext=r_ext, dx=dx, r=r_ext - dx, e=e)
# [end: solve]


def surface_ratio(r_phys, r_ext):
    """phi(R)/phi(0) = sin(pi R/R~)/(pi R/R~) for the fundamental mode."""
    y = math.pi * r_phys / r_ext
    return math.sin(y) / y


def graphite_sphere():
    c = lamarsh_u_graphite(lamarsh_example("ex6_8")["rho_U235"])
    r_ext = math.pi / math.sqrt(model.material_buckling(c["kinf"], c["L2"]))
    return dict(kinf=c["kinf"], r_ext=r_ext,
                r=r_ext - model.extrapolation_distance(c["D"]))


def main():
    s = solve()
    r = Report()
    r.kv("Sigma_a = N_Pu s_a,Pu + N_Na s_a,Na", s["s_a"], ".6f", "1/cm")
    r.kv("nu Sigma_f = N_Pu nu s_f", s["nusf"], ".6f", "1/cm")
    r.kv("Sigma_tr", s["s_tr"], ".5f", "1/cm")
    r.kv("D = 1/(3 Sigma_tr)", s["d"], ".4f", "cm")
    r.kv("k_inf = nu Sigma_f / Sigma_a", s["kinf"], ".4f")
    r.kv("L^2 = D / Sigma_a", s["l2"], ".1f", "cm2")
    r.kv("B_m^2", s["bm2"], ".4e", "1/cm2")
    r.kv("R~ = pi / B_m", s["r_ext"], ".2f", "cm")
    r.kv("d = 0.7104 x 3D", s["dx"], ".2f", "cm")
    r.kv("R = R~ - d", s["r"], ".2f", "cm")
    r.kv("R in transport mean free paths", s["r"] / (3 * s["d"]), ".2f")
    r.kv("printed in the textbook R~, R",
         f"{s['e']['Rc_ext_cm']} cm, {s['e']['Rc_cm']} cm")
    r.kv("leakage fraction 1 - 1/k_inf", 1 - 1 / s["kinf"], ".4f")
    r.kv("phi(R)/phi(0) at the physical surface",
         surface_ratio(s["r"], s["r_ext"]), ".4f")
    g = graphite_sphere()
    r.line()
    r.line("Same steps for the U-235/graphite mixture (Lamarsh Ex. 6.8)")
    r.kv("R~ = pi / B_m", g["r_ext"], ".1f", "cm")
    r.kv("R = R~ - d", g["r"], ".1f", "cm")
    r.kv("leakage fraction 1 - 1/k_inf", 1 - 1 / g["kinf"], ".4f")
    r.kv("phi(R)/phi(0) at the physical surface",
         surface_ratio(g["r"], g["r_ext"]), ".4f")
    r.line()
    b = math.sqrt(s["bm2"])
    r.line("Centre limit of sin(B r)/r (should approach B)")
    r.table(["r cm", "sin(Br)/r 1/cm", "B 1/cm"],
            [[x, lib_g.sphere_shape(x, b), b] for x in (10.0, 1.0, 0.1, 0.01)],
            [".2f", ".6f", ".6f"])
    r.save("companion/ch07/expected/lesson_g_sphere.txt")


if __name__ == "__main__":
    main()
