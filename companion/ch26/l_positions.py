"""Lessons sec-ch26-c-inventory, -c-spectra, -c-volume: the HRR irradiation
positions as a teaching object. Fluxes are READ from Chapter 10's hand-over
file (ANL trap and fuel averages), Chapter 10's equivalent-cylinder profile
(reflector positions, model values) and Chapter 6's teaching positions
(A-100, pneumatic). Nothing here computes an absolute flux.

    python companion/ch26/l_positions.py
"""
from __future__ import annotations

import math
import os
import re

import numpy as np

from common import (COMP, Report, active_height_cm, ch10_handover, ch10_reflector_profile, data,
                    element_box_cm, lattice_cell_cm, save, sigma, spectrum, t26, F_CORE, F_TRAP)
from homayoun.chapters import load

CENTRE = load(25, "model").positions()["trap_centre"]      # phi_th and f = 35 of the trap centre line


def slot_mean_cos(lo: float, hi: float) -> float:
    """Exact mean of cos(pi z / H_ext) over [lo, hi] cm: eq-ch26-slot (closed form)."""
    return H_EXT / (math.pi * (hi - lo)) * (math.sin(math.pi * hi / H_EXT) - math.sin(math.pi * lo / H_EXT))


H_EXT = 76.0          # extrapolated height of the chopped cosine (Chapter 10)


def graphite_peak() -> float:
    """phi2 at the thermal peak of the graphite-row reflector relative to the
    fuel average (Chapter 10 we12_positions.txt, graphite row + water)."""
    txt = open(os.path.join(COMP, "ch10", "expected", "we12_positions.txt"), encoding="utf-8").read()
    part = txt.split("graphite row + water:")[1]
    m = re.search(r"reflector th\. peak\s+([\d.]+)\s+([\d.]+)\s+([\d.]+)", part)
    return float(m.group(3))


ANL = "ANL BOL benchmark flux, read from the Chapter 10 hand-over"
MC_F = ("mean over the water-filled trap from the book's own Monte Carlo (Chapter 17), 23 +- 3; a target "
        "lowers it (computed; inputs tag c: the burned-fuel composition of that calculation)")
MC_FC = ("trap centre line of the same Monte Carlo, about 35 (Chapter 25, A-491), empty trap "
         "(computed; inputs tag c: the burned-fuel composition of that calculation)")
CONV = ("Chapter 10 conversion of the ANL phi2 with the Chapter 6 spectrum form "
        "(computed; inputs tag c: the joining energy and form of the teaching spectrum, A-100)")
MODEL = ("Chapter 10 two-group model, no published benchmark (computed from the ANL fuel-average phi2, tag b; "
         "inputs tag c: the teaching reflector model and the pitch positions chosen here)")
# the tag is AUTHORED per value here, never inferred from a source string (D-932a):
# c = a value the book chooses, b = a published benchmark, m = a result the program computes (D-936)
PROV = {
    "flux trap, centre": dict(phi2=("b", ANL), phi_th=("m", CONV), f=("m", MC_FC)),
    "flux trap, average": dict(phi2=("b", ANL), phi_th=("m", CONV), f=("m", MC_F)),
    "in-core (fuel avg)": dict(phi2=("b", ANL), phi_th=("m", CONV), f=("c", "Chapter 6 teaching value (A-100)")),
    "graphite row": dict(phi2=("m", MODEL), phi_th=("c", "Chapter 6 teaching value (A-100)"),
                         f=("c", "Chapter 6 teaching value (A-100)")),
    "reflector pitch 4": dict(phi2=("m", MODEL)),
    "reflector pitch 5": dict(phi2=("m", MODEL)),
    "pneumatic tube": dict(phi_th=("c", "illustrative value of this chapter (A-503)"),
                           f=("c", "illustrative value of this chapter (A-503)")),
}


def positions() -> list[dict]:
    fuel = ch10_handover("anl.bol.phi2.fuel_avg.axial_avg")
    px, py = lattice_cell_cm()
    r, f2 = ch10_reflector_profile()
    r4 = 3 * px + px / 2           # centre of the first reflector pitch on the trap row
    r5 = 3 * px + 1.5 * px
    f4 = float(np.interp(r4, r, f2))
    f5 = float(np.interp(r5, r, f2))
    pos = t26("pneumatic")
    sp = data.reg("spectra06.phi_th")
    ff = data.reg("spectra06.f_ratio")
    names = data.reg("spectra06.positions")
    out = [
        dict(name="flux trap, centre", n=1, phi2=ch10_handover("anl.bol.phi2.trap_centre.axial_avg"),
             phi_th=CENTRE["phi_th"], f=CENTRE["f"], src="ANL BOL, Ch 17"),
        dict(name="flux trap, average", n=1, phi2=ch10_handover("anl.bol.phi2.trap_vol_avg.axial_avg"),
             phi_th=ch10_handover("anl.bol.phi_th.trap_vol_avg.axial_avg"), f=F_TRAP,
             src="ANL BOL, Ch 6"),
        dict(name="in-core (fuel avg)", n=25, phi2=fuel, phi_th=ch10_handover("anl.bol.phi_th.fuel_avg.axial_avg"),
             f=F_CORE, src="ANL BOL"),
        dict(name="water corner", n=4, phi2=None, phi_th=None, f=None, src="not published"),
        dict(name="graphite row", n=8, phi2=graphite_peak() * fuel, phi_th=float(sp[2]), f=float(ff[2]),
             src="Ch 10 model"),
        dict(name="reflector pitch 4", n=1, phi2=f4 * fuel, phi_th=None, f=None, src="Ch 10 model"),
        dict(name="reflector pitch 5", n=1, phi2=f5 * fuel, phi_th=None, f=None, src="Ch 10 model"),
        dict(name="pneumatic tube", n=1, phi2=None, phi_th=float(pos["phi_th"]), f=float(pos["f"]),
             src="illustrative"),
    ]
    for row in out:
        row["prov"] = PROV.get(row["name"], {})
    return out


def main() -> None:
    px, py = lattice_cell_cm()
    ex, ey = element_box_cm()
    h = active_height_cm()
    # ---------------------------------------------------------------- inventory
    rep = Report()
    rep.line("HRR benchmark grid 6 x 5 = 30 positions: 21 standard + 4 control")
    rep.line("elements, 1 water-filled trap, 4 water corners (Chapter 11 core map);")
    rep.line("graphite blocks on two faces. Fluxes in n/(cm2 s), 10 MW.")
    rows = []
    for p in positions():
        rows.append([p["name"], p["n"], p["phi2"] if p["phi2"] else float("nan"),
                     p["phi_th"] if p["phi_th"] else float("nan"), p["f"] if p["f"] else float("nan"), p["src"]])
    def fmt(v, s):
        return "-" if isinstance(v, float) and math.isnan(v) else format(v, s)
    hdr = ["position", "n", "phi2", "phi_th", "f", "source"]
    cells = [[r[0], str(r[1]), fmt(r[2], ".3e"), fmt(r[3], ".3e"), fmt(r[4], ".1f"), r[5]] for r in rows]
    w = [max(len(h_), *(len(c[i]) for c in cells)) for i, h_ in enumerate(hdr)]
    rep.line("  ".join(h_.ljust(w[i]) if i in (0, 5) else h_.rjust(w[i]) for i, h_ in enumerate(hdr)).rstrip())
    rep.line("  ".join("-" * x for x in w).rstrip())
    for c in cells:
        rep.line("  ".join(c[i].ljust(w[i]) if i in (0, 5) else c[i].rjust(w[i]) for i in range(6)).rstrip())
    rep.line()
    fuel = ch10_handover("anl.bol.phi2.fuel_avg.axial_avg")
    rep.kv("trap centre / core average (ANL)", ch10_handover("anl.bol.phi2.trap_centre.axial_avg") / fuel, ".3f")
    rep.kv("trap average / core average (ANL)", ch10_handover("anl.bol.phi2.trap_vol_avg.axial_avg") / fuel, ".3f")
    rep.kv("trap / core, phi_th (activation ratio)", ch10_handover("anl.bol.phi_th.trap_vol_avg.axial_avg")
           / ch10_handover("anl.bol.phi_th.fuel_avg.axial_avg"), ".3f")
    rep.kv("pneumatic phi_th / trap average phi_th",
           float(t26("pneumatic")["phi_th"]) / ch10_handover("anl.bol.phi_th.trap_vol_avg.axial_avg"), ".3f")
    rep.line("phi2 = n vbar kind (group flux); phi_th = n_th v0 (D-904); '-' = none")
    save(rep, "l_inventory")

    # ---------------------------------------------------------------- spectra
    rep = Report()
    rep.line("Share of the epithermal part in the capture rate per atom,")
    rep.line("share = I0 / (sigma0 g f + I0), Hogdahl form with the g factor")
    cols = [(k, spectrum(k)[1]) for k in ("trap", "in-core", "graphite", "pneumatic")]
    rows = []
    for nuc, label in (("Au-197", "Au-197 (n,g)"), ("Co-59", "Co-59 (n,g)"), ("Cu-63", "Cu-63 (n,g)"),
                       ("Mn-55", "Mn-55 (n,g)"), ("Te-130", "Te-130 (n,g)"), ("Mo-98", "Mo-98 (n,g)"),
                       ("Lu-176", "Lu-176 (n,g)"), ("Lu-175", "Lu-175 (n,g)")):
        s0, i0 = sigma(nuc, "sigma_g"), sigma(nuc, "I_g")
        g = sigma(nuc, "g_g") if nuc != "Lu-176" else 1.828     # Chapter 6, 38 C
        row = [label, i0 / s0]
        for _, f in cols:
            row.append(i0 / (s0 * g * f + i0))
        rows.append(row)
    rep.table(["reaction", "Q0"] + [c for c, _ in cols], rows, ["", ".2f", ".3f", ".3f", ".3f", ".3f"])
    rep.line("f: " + ", ".join(f"{k} {f:g}" for k, f in cols) + " (Chapter 6, spectra06)")
    rep.line("Lu-176 uses g = 1.828 (38 C, Chapter 6); Q0 = I0 / sigma_0")
    rep.line()
    rep.line("Fast-to-thermal group ratio phi1/phi2 (Chapter 10, fixed power)")
    from common import ch10_ratio_table
    import csv
    path = os.path.join(os.path.dirname(COMP), "diagrams", "data", "ch10-positions.csv")
    with open(path, newline="") as fh:
        rr = list(csv.DictReader(fh))
    for nm, r in zip(["trap centre", "trap average", "fuel inner edge", "fuel average", "fuel outer edge",
                      "reflector thermal peak"], rr):
        rep.kv(nm, float(r["fast"]) / float(r["th"]), ".3f")
    rep.line("phi1 is the whole group above 0.625 eV; threshold reactions see its hard part")
    save(rep, "l_spectra")

    # ---------------------------------------------------------------- volume
    rep = Report()
    rep.kv("lattice cell (pitch) x, y", f"{px} x {py}", "", "cm")
    rep.kv("element outer box x, y", f"{ex} x {ey}", "", "cm")
    rep.kv("active height", h, ".1f", "cm")
    rep.kv("cell volume 7.7 x 8.1 x 60", px * py * h, ".1f", "cm3")
    rep.kv("element-box volume 7.6 x 8.05 x 60", ex * ey * h, ".1f", "cm3")
    rep.kv("difference (cell over box)", 100 * (px * py / (ex * ey) - 1), "+.2f", "%")
    rep.kv("equal-area radius of the cell", math.sqrt(px * py / math.pi), ".3f", "cm")
    rep.line()
    cap = data.reg("ch23.capsule")
    r_g = 1.005
    rep.kv("guide-tube inner radius (Chapter 23: 10.05 mm)", r_g, ".3f", "cm")
    rep.kv("guide tube outer radius (+ 1 mm wall)", r_g + 0.1, ".3f", "cm")
    sp = float(t26("layouts")["spacing_cm"])
    rep.kv("centre spacing used for 2 x 2 and 3 x 3", sp, ".2f", "cm")
    for n_side in (1, 2, 3):
        w = (n_side - 1) * sp + 2 * (r_g + 0.1)
        rep.kv(f"{n_side} x {n_side} array: width incl. tubes", w, ".2f", "cm")
    rep.line(f"cell width {px} cm (x) and {py} cm (y): 3 x 3 leaves {px - (2 * sp + 2.21):.2f} cm in x")
    rep.line()
    rep.line("Axial slots: cos(pi z / H_e), H_e = 76 cm; slot averages (20 cm slots)")
    rows = []
    for lo, hi, nm in ((-10, 10, "middle"), (10, 30, "upper"), (-30, -10, "lower")):
        avg = slot_mean_cos(lo, hi)
        rows.append([nm, lo, hi, avg, math.cos(math.pi * hi / H_EXT) if hi > 0 else math.cos(math.pi * lo / H_EXT)])
    rep.table(["slot", "z lo", "z hi", "mean cos", "cos at far end"], rows, ["", ".0f", ".0f", ".4f", ".4f"])
    rep.kv("average over the whole 60 cm (Chapter 10: 0.7627 of midplane)",
           slot_mean_cos(-30.0, 30.0), ".4f")
    rep.line()
    dens = float(data.reg("ch23.target_props")["Lu2O3"]["density"])
    rep.line("Capsule volume of the TeO2 teaching target (Chapter 23: 20 g, R 6 mm,")
    rep.line("relative density 0.7, crystal density 5.9 g/cm3)")
    vol = 20.0 / (0.7 * 5.9)
    rep.kv("target volume", vol, ".3f", "cm3")
    rep.kv("target length at R = 6 mm", vol / (math.pi * 0.36), ".2f", "cm")
    save(rep, "l_volume")


if __name__ == "__main__":
    main()
