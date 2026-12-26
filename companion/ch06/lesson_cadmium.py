"""Lesson 6-h: the cadmium filter (Cd-113 0.18 eV level, ENDF/B-VIII.0)
and the cadmium ratio of flux monitors in the Hogdahl convention."""
from __future__ import annotations

import numpy as np

import inputs as inp
from inputs import model as m
from homayoun import data
from homayoun.report import Report, write_csv

MON = ["Au-197", "Co-59", "In-115", "Zr-94", "Zr-96", "Lu-176"]
F_SCAN = [5, 12, 23, 60, 150]


# [start: solve]
def sigma_t_cd(e):
    """Total cross section per Cd atom (b): Cd-113 capture (293.6 K) times its
    abundance plus the element's bound scattering (Sears)."""
    r = inp.resonances("Cd-113")
    cap = m.doppler_capture(e, r["rows"], r["awr"], r["spin"], 293.6)
    s_el = float(inp.element("Cd")["sigma_s_bound"])
    return data.abundance("Cd-113") * cap + s_el


def filter_table(e):
    n_cd = m.number_density(inp.density("Cd"), inp.atomic_weight("Cd"))
    st = sigma_t_cd(e)
    rows, curves = [], {}
    for t_mm in inp.reg("cdratio06.cd_thickness_scan_mm"):
        tau = n_cd * st * m.BARN * t_mm / 10.0
        tb, ti = np.exp(-tau), m.transmission_isotropic(tau)
        rows.append((t_mm, m.half_transmission_energy(e, tb),
                     m.equivalent_cutoff(e, tb),
                     m.half_transmission_energy(e, ti),
                     m.equivalent_cutoff(e, ti),
                     float(np.interp(m.E0, e, tb))))
        curves[t_mm] = (tb, ti)
    return rows, curves


def q0(nuc):
    return inp.xs(nuc, "I_g") / inp.xs(nuc, "sigma_g")


def solve():
    e = np.logspace(-3, 2, 20001)
    rows, curves = filter_table(e)
    rcd = [(n, q0(n), [m.cd_ratio(inp.xs(n, "sigma_g"), inp.xs(n, "I_g"), f)
                       for f in F_SCAN]) for n in MON]
    return e, rows, curves, rcd
# [end: solve]


def main():
    e, rows, curves, rcd = solve()
    r = Report()
    r.line("Cadmium filter: energies in eV (beam = normal incidence,")
    r.line("iso = isotropic incidence 2 E3(tau)); E_eq = step cut-off giving")
    r.line("the same rate for a 1/v detector in a 1/E flux")
    r.line()
    r.table(["t mm", "T=0.5 beam", "E_eq beam", "T=0.5 iso", "E_eq iso",
             "T(0.0253)"], [list(x) for x in rows],
            [".1f", ".3f", ".3f", ".3f", ".3f", ".2e"])
    r.line()
    r.line("Cadmium ratio R_Cd = 1 + f/Q0 (Q0 = I0/sigma0, data file values)")
    r.table(["monitor", "Q0"] + [f"f={f}" for f in F_SCAN],
            [[n, q] + v for n, q, v in rcd], ["s", ".3g"] + [".3f"] * len(F_SCAN))
    r.save("companion/ch06/expected/lesson_cadmium.txt")
    sel = (e >= 0.01) & (e <= 10.0)
    idx = np.nonzero(sel)[0][::40]
    write_csv("diagrams/data/ch06-cadmium.csv", ["E", "b05", "b10", "i10"],
              [[e[i], curves[0.5][0][i], curves[1.0][0][i], curves[1.0][1][i]]
               for i in idx], ".5g")


if __name__ == "__main__":
    main()
