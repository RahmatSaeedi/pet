"""Worked example 31-3 (A): choose L/D for a radiograph of a 0.5 cm water
layer (0.2 cm) inside 3 cm of aluminium, gap 5 cm, then the image-plane flux, the exposure time
and the signal-to-noise ratio. Output: expected/we3_image.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, m
import l_e_image as e


# [start: solve]
def design(l_gap, blur_um, phi0, fluence):
    """L/D that makes the geometric blur equal the detector blur, its flux
    and the exposure time to reach the fluence."""
    b_cm = blur_um * 1.0e-4
    ld = l_gap / b_cm
    flux = phi0 * m.inlet_to_image(ld)
    return ld, flux, fluence / flux
# [end: solve]


def main():
    r = {**c.reg("radiography"), **c.reg("examples")["we3"]}
    pos = c.position(r["position"])
    rep = Report()
    rep.line("WE 31-3: neutron radiograph of water in aluminium")
    ld, flux, t = design(r["gap_cm"], r["detector_blur_um"], pos["phi_th"],
                         r["fluence_for_image_n_per_cm2"])
    rep.kv("L/D with U_g = b", ld, ".1f")
    rep.kv("image-plane flux (n/cm2/s)", flux, ".4e")
    rep.kv("exposure time for 1e7 n/cm2 (s)", t, ".4f")
    rep.kv("total blur sqrt(U_g^2 + b^2) (mm)", math.hypot(r["gap_cm"] / ld, r["detector_blur_um"] * 1e-4) * 10, ".4f")
    sw, _, _ = e.lamarsh("H2O")
    sal, _, _ = e.lamarsh("Al")
    n0 = r["fluence_for_image_n_per_cm2"] * (r["detector_blur_um"] * 1e-4) ** 2
    t_w, t_al = r["sample_water_cm"], r["sample_al_cm"]
    n_a = n0 * math.exp(-sal * t_al)
    n_b = n0 * math.exp(-sal * (t_al - t_w) - sw * t_w)
    rep.kv("incident neutrons per pixel", n0, ".1f")
    rep.kv("counts behind Al only", n_a, ".1f")
    rep.kv("counts behind Al with water layer", n_b, ".1f")
    rep.kv("contrast of the water layer (base: Al only)", 1 - n_b / n_a, ".4f")
    rep.kv("SNR", (n_a - n_b) / math.sqrt(n_a + n_b), ".2f")
    rep.line()
    rows = []
    for name, ld2 in (("L/D = 200", 200.0), ("L/D = 500", 500.0), ("L/D = 1000", 1000.0)):
        fl = pos["phi_th"] * m.inlet_to_image(ld2)
        ug = r["gap_cm"] / ld2 * 10
        rows.append([name, fl, ug, math.hypot(ug, r["detector_blur_um"] * 1e-3),
                     r["fluence_for_image_n_per_cm2"] / fl,
                     ])
    rep.table(["case", "flux", "U_g mm", "blur mm", "t_exp s"], rows,
              ["s", ".3e", ".3f", ".3f", ".4f"])
    rep.line("the flux falls 4x for each doubling of L/D")
    rep.save("companion/ch31/expected/we3_image.txt")


if __name__ == "__main__":
    main()
