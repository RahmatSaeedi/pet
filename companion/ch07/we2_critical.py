"""WE 7-2 (A): critical dimensions of a bare slab, sphere and least-volume
finite cylinder for two textbook compositions: the fast Pu-239/Na assembly
of Lamarsh Example 6.3 (one-group constants of Table 6.1) and the thermal
U-235/water mixture of Example 6.6 (modified one-group, M^2 = L^2 + tau)."""
from __future__ import annotations

import math

from common import dd, lamarsh_example, model, moderator
import modified
from homayoun.report import Report


# [start: solve]
def fast_constants():
    t = dd()["one_group_fast"]
    e = lamarsh_example("ex6_3")
    npu, nna = e["N_Pu239"], e["N_Na"]
    s_a = npu * t["Pu-239"]["sigma_a"] + nna * t["Na"]["sigma_a"]
    nusf = npu * t["Pu-239"]["nu"] * t["Pu-239"]["sigma_f"]
    s_tr = npu * t["Pu-239"]["sigma_tr"] + nna * t["Na"]["sigma_tr"]
    d = model.diffusion_coefficient(s_tr)
    return {"kinf": nusf / s_a, "M2": d / s_a, "D": d}


def thermal_constants():
    a = modified.ex6_6()
    return {"kinf": a["kinf"], "M2": a["m2"], "D": moderator("H2O")["D_cm"]}


def dimensions(c):
    b2 = model.material_buckling(c["kinf"], c["M2"])
    dx = model.extrapolation_distance(c["D"])
    slab = model.critical_size("slab", b2) - 2 * dx
    sph = model.critical_size("sphere", b2) - dx
    r_t, h_t = model.min_volume_cylinder(b2)
    r, h = r_t - dx, h_t - 2 * dx
    return dict(b2=b2, dx=dx, slab=slab, sph=sph, r=r, h=h,
                v_sph=4 / 3 * math.pi * sph ** 3, v_cyl=math.pi * r * r * h)
# [end: solve]


def solve():
    return {"fast Pu/Na": (fast_constants(), dimensions(fast_constants())),
            "thermal U/H2O": (thermal_constants(),
                              dimensions(thermal_constants()))}


def main():
    res = solve()
    r = Report()
    rows = []
    for name, (c, x) in res.items():
        rows.append([name, c["kinf"], c["M2"], c["D"], x["b2"], x["dx"]])
    r.table(["composition", "k_inf", "M2 cm2", "D cm", "B_m2 1/cm2",
             "d cm"], rows, ["s", ".4f", ".1f", ".3f", ".4e", ".2f"])
    r.line()
    r.line("Physical critical sizes (extrapolation distance removed)")
    r.table(["composition", "slab a", "sphere R", "cyl R", "cyl H"],
            [[n, x["slab"], x["sph"], x["r"], x["h"]] for n, (c, x) in res.items()],
            ["s", ".1f", ".1f", ".1f", ".1f"])
    r.line()
    r.table(["composition", "V sphere L", "V cyl L", "cyl/sphere"],
            [[n, x["v_sph"] / 1e3, x["v_cyl"] / 1e3, x["v_cyl"] / x["v_sph"]]
             for n, (c, x) in res.items()], ["s", ".1f", ".1f", ".3f"])
    e = lamarsh_example("ex6_3")
    r.line()
    r.kv("Lamarsh Ex. 6.3 printed R_ext, R", f"{e['Rc_ext_cm']} cm, {e['Rc_cm']} cm")
    c, x = res["fast Pu/Na"]
    r.kv("this code R_ext, R",
         f"{x['sph'] + x['dx']:.1f} cm, {x['sph']:.1f} cm")
    r.save("companion/ch07/expected/we2_critical.txt")


if __name__ == "__main__":
    main()
