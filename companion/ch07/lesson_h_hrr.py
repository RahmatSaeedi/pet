"""Lesson h-modified: the fresh-LEU cell of the IAEA 10 MW benchmark (EIR
two-group constants, TECDOC-233 App. F-3) collapsed to one group, step by
step; k of the HRR-size cylinder with thermal-only L^2 (plain one-group),
with M^2 (modified one-group), bare and with the benchmark's 8 cm savings."""
from __future__ import annotations

from common import data, model
import lib_h
from homayoun.report import Report


# [start: solve]
def solve():
    d1, d2, sa1, sa2, nf1, nf2, s12, kinf = data.reg("hrr_xs2g.fuel_leu_bu0")
    c = lib_h.collapse_two_group(d1, d2, sa1, sa2, nf1, nf2, s12)
    r = data.reg("hrr.fuel_trap_radius_cm")
    h = data.reg("hrr.active_height") / 10
    b2_bare = model.buckling("fcyl", r, h)
    b2_8 = data.reg("hrr.anl_buckling_cm2")
    k = {"thermal L2 only, bare": lib_h.k_bare(kinf, c["L2"], b2_bare),
         "M2, bare": lib_h.k_bare(kinf, c["M2"], b2_bare),
         "M2, 8 cm savings": lib_h.k_bare(kinf, c["M2"], b2_8),
         "two-group, bare": lib_h.k_two_group(d1, d2, sa1, sa2, nf1, nf2,
                                              s12, b2_bare),
         "two-group, 8 cm savings": lib_h.k_two_group(
             d1, d2, sa1, sa2, nf1, nf2, s12, b2_8)}
    return dict(raw=(d1, d2, sa1, sa2, nf1, nf2, s12), kinf=kinf, c=c,
                b2_bare=b2_bare, b2_8=b2_8, k=k,
                anl=data.reg("hrr_anl.keff_leu_fresh"))
# [end: solve]


def main():
    s = solve()
    c = s["c"]
    r = Report()
    r.line("EIR fresh LEU cell: D1 D2 Sa1 Sa2 nuSf1 nuSf2 S12")
    r.line("  " + "  ".join(f"{x:.4g}" for x in s["raw"]))
    r.kv("L1^2 = D1/(Sa1 + S12)", c["L1"], ".2f", "cm2")
    r.kv("L2^2 = D2/Sa2", c["L2"], ".3f", "cm2")
    r.kv("M^2 = L1^2 + L2^2", c["M2"], ".2f", "cm2")
    r.kv("fast share L1^2/M^2", c["L1"] / c["M2"], ".3f")
    r.kv("p = S12/(Sa1 + S12)", c["p_slow"], ".4f")
    r.kv("k_inf from the two groups", c["kinf"], ".4f")
    r.kv("k_inf published (EIR)", s["kinf"], ".6f")
    r.line()
    r.kv("B^2 bare (R 22.72, H 60, d = 0)", s["b2_bare"], ".4e", "1/cm2")
    r.kv("B^2 with 8 cm savings (ANL)", s["b2_8"], ".4e", "1/cm2")
    for key, val in s["k"].items():
        r.kv(f"k, {key}", val, ".4f")
    r.kv("ANL k_eff, fresh LEU core", s["anl"], ".5f")
    r.save("companion/ch07/expected/lesson_h_hrr.txt")


if __name__ == "__main__":
    main()
