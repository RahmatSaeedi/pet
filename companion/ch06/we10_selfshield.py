"""WE 6-10 (N): self-shielded U-238 capture resonance integral in the
narrow-resonance (Bondarenko) form as a function of the dilution cross
section sigma_d, at 293.6 K and 600 K; HRR meat and cell values of sigma_d
from WE 6-4. A preview of Chapters 8, 9 and 13."""
from __future__ import annotations

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun.report import Report
import we4_meat

SIGMA_D = [1.0e6, 3000.0, 1000.0, 300.0, 100.0, 30.0, 10.0]


# [start: solve]
def sigma_pot(r):
    """Potential scattering 4 pi R^2 of the absorber (b; R in fm)."""
    return 4.0 * np.pi * r["radius_fm"] ** 2 / 100.0


def curves(t_k):
    r = inp.resonances("U-238")
    top = max(x[0] for x in r["rows"]) * 1.02
    e = m.log_grid(inp.conv("E_cd_eV"), top, r["rows"], n_dec=300, n_res=400)
    cap, tot = m.doppler_capture_total(e, r["rows"], r["awr"], r["spin"], t_k,
                                       r["radius_fm"])
    return e, cap, tot, top


def solve():
    w4 = we4_meat.solve()
    sbs = SIGMA_D + [w4["sb_cell"], w4["sb_meat"]]
    sp = sigma_pot(inp.resonances("U-238"))   # inside tot; NR numerator
    out = {}
    for t in (293.6, 600.0):
        e, cap, tot, top = curves(t)
        out[t] = [m.ri_self_shielded(e, cap, tot, sb, inp.conv("E_cd_eV"),
                                     top, sp) for sb in sbs]
    return sbs, out, w4["sb_cell"], w4["sb_meat"]
# [end: solve]


def main():
    sbs, out, sb_cell, sb_meat = solve()
    r = Report()
    r.line("U-238 capture RI (b), 0.5 eV - 1 keV, stored l = 0 levels, NR form")
    r.line("weight (sigma_p + sigma_d)/(sigma_t + sigma_d); sigma_t holds")
    r.line(f"sigma_p = 4 pi R^2 = {sigma_pot(inp.resonances('U-238')):.2f} b")
    r.line()
    rows = []
    for i, sb in enumerate(sbs):
        lab = "cell" if i == len(SIGMA_D) else "meat" if i > len(SIGMA_D) else ""
        rows.append([f"{sb:.4g} {lab}".strip(), out[293.6][i], out[600.0][i],
                     100 * (out[600.0][i] / out[293.6][i] - 1)])
    r.table(["sigma_d b", "I 293.6 K", "I 600 K", "Doppler %"], rows,
            ["s", ".4g", ".4g", "+.2f"])
    r.line()
    r.kv("self-shielding factor, cell", out[293.6][-2] / out[293.6][0], ".3f")
    r.kv("self-shielding factor, meat only", out[293.6][-1] / out[293.6][0], ".3f")
    r.save("companion/ch06/expected/we10_selfshield.txt")


if __name__ == "__main__":
    main()
