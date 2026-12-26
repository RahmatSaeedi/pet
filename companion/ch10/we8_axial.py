"""WE 10-8 (A/M): the axial reflector savings of the benchmark and two
checks against ANL's published numbers.

1. The chopped cosine: axial average / midplane of cos(pi z/H_ext) over the
   60 cm active height with H_ext = 60 + 2 x 8 cm, against ANL's trap-centre
   axial average / midplane (TECDOC-233 F-1 Table 11).
2. ANL's cell buckling: (pi/H_ext)^2 + (j0/(R + 8))^2 with R = 22.72 cm,
   against the published 7.8367e-3 cm^-2.
3. Two-group k of a bare cylinder with that buckling (EIR fresh fuel),
   against ANL's x-y keff of the fresh core.
4. The 8 cm convention against the two-group water savings of WE 10-1.
"""
from __future__ import annotations

import math

from slabcase import mats, thickness
from common import data, fuel, height_ext, model
from homayoun.report import Report


# [start: solve]
def solve():
    h = data.reg("hrr.active_height") / 10.0
    d = data.reg("hrr.axial_reflector_savings_cm")
    avg = model.chopped_cosine_avg(h, height_ext())
    bol = data.reg("hrr_anl.flux_leu_bol")
    eol = data.reg("hrr_anl.flux_leu_eol")
    r = data.reg("hrr.fuel_trap_radius_cm")
    b2 = (math.pi / (h + 2 * d)) ** 2 + (model.J0_ZERO / (r + d)) ** 2
    k2 = model.k_bare(fuel("bu0"), b2)
    f, refl = mats()
    sav_w = model.slab_savings_two_group(f, refl["water"], thickness())
    return dict(avg=avg, anl_bol=bol[5] / bol[6], anl_eol=eol[5] / eol[6],
                b2=b2, b2_anl=data.reg("hrr.anl_buckling_cm2"), k2=k2,
                k_anl=data.reg("hrr_anl.keff_leu_fresh"), d=d, sav_w=sav_w,
                peak_avg=1 / avg)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("1. Chopped cosine, H = 60 cm, H_ext = 76 cm")
    r.kv("axial average / midplane (model)", s["avg"], ".4f")
    r.kv("ANL trap centre avg/midplane BOL", s["anl_bol"], ".4f")
    r.kv("ANL trap centre avg/midplane EOL", s["anl_eol"], ".4f")
    r.kv("midplane / axial average", s["peak_avg"], ".4f")
    r.line()
    r.line("2. Cell buckling of the ANL calculation")
    r.kv("recomputed (pi/H)^2 + (j0/R)^2", s["b2"], ".5e", "cm^-2")
    r.kv("published", s["b2_anl"], ".5e", "cm^-2")
    r.kv("relative difference", (s["b2"] - s["b2_anl"]) / s["b2_anl"], "+.1e")
    r.line()
    r.line("3. Two-group k of the bare cylinder with that buckling")
    r.kv("k (EIR constants, fresh)", s["k2"], ".5f")
    r.kv("ANL x-y keff, fresh core", s["k_anl"], ".5f")
    r.kv("difference (pcm)", 1e5 * (s["k2"] - s["k_anl"]), "+.0f")
    r.line()
    r.line("4. Axial savings convention against two-group water savings")
    r.kv("benchmark convention", s["d"], ".1f", "cm")
    r.kv("two-group water savings (WE 10-1)", s["sav_w"], ".2f", "cm")
    r.save("companion/ch10/expected/we8_axial.txt")


if __name__ == "__main__":
    main()
