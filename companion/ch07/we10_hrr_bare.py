"""WE 7-10 (A): the HRR core in modified one-group theory. The benchmark's
two-group LEU cell constants (EIR, TECDOC-233 App. F-3) are collapsed to
k_inf and M^2 = D1/(Sa1 + S12) + D2/Sa2 (A-121); k of the equal-area
cylinder follows for a bare core (d = 0) and with the benchmark's 8 cm
reflector-savings convention, and is compared with ANL's diffusion result
for the fresh LEU core."""
from __future__ import annotations

from common import data, model
from we3_peaking import hrr_cylinder
from homayoun.report import Report

BURNUPS = ["fuel_leu_bu0", "fuel_leu_bu5", "fuel_leu_bu10", "fuel_leu_bu29",
           "fuel_leu_bu48"]


# [start: solve]
def collapse(key):
    d1, d2, sa1, sa2, nf1, nf2, s12, kinf = data.reg(f"hrr_xs2g.{key}")
    l1, l2 = d1 / (sa1 + s12), d2 / sa2           # fast and thermal areas
    k_cell = (nf1 + nf2 * s12 / sa2) / (sa1 + s12)
    return dict(L1=l1, L2=l2, M2=l1 + l2, kinf=kinf, k_cell=k_cell)


def solve():
    r, h = hrr_cylinder()
    d8 = data.reg("hrr.axial_reflector_savings_cm")
    b2_bare = model.buckling("fcyl", r, h)
    b2_refl = data.reg("hrr.anl_buckling_cm2")
    rows = []
    for key, bu in zip(BURNUPS, data.reg("hrr_xs2g.burnups_pct")):
        c = collapse(key)
        rows.append((bu, c["L1"], c["L2"], c["M2"], c["kinf"], c["k_cell"],
                     c["kinf"] * model.non_leakage(c["M2"], b2_bare),
                     c["kinf"] * model.non_leakage(c["M2"], b2_refl)))
    fresh = rows[0]
    return dict(r=r, h=h, d8=d8, b2_bare=b2_bare, b2_refl=b2_refl,
                rows=rows, leak_bare=1 - model.non_leakage(fresh[3], b2_bare),
                leak_refl=1 - model.non_leakage(fresh[3], b2_refl),
                k_need=model.kinf_needed(b2_bare, fresh[3]),
                anl=data.reg("hrr_anl.keff_leu_fresh"))
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.kv("B2 bare (R, H, d = 0)", s["b2_bare"], ".4e", "1/cm2")
    r.kv("B2 with 8 cm savings (ANL)", s["b2_refl"], ".4e", "1/cm2")
    r.line()
    r.table(["burnup %", "L1^2", "L2^2", "M^2", "k_inf", "k_inf chk",
             "k bare", "k 8 cm"], [list(x) for x in s["rows"]],
            [".2f", ".1f", ".2f", ".1f", ".4f", ".4f", ".4f", ".4f"])
    r.line()
    r.kv("fresh fuel: leakage, bare", s["leak_bare"], ".3f")
    r.kv("fresh fuel: leakage, 8 cm savings", s["leak_refl"], ".3f")
    r.kv("k_inf a bare core would need", s["k_need"], ".3f")
    r.kv("ANL k_eff, all fresh LEU (DIF2D)", s["anl"], ".5f")
    r.save("companion/ch07/expected/we10_hrr_bare.txt")


if __name__ == "__main__":
    main()
