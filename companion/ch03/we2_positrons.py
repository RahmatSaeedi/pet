"""WE 3-2 (A): an offer of Sc-44, judged with the tools of the decay
lessons: end point from AME2020 masses, positrons per decay, the share that
survives a four-hour trip, a range estimated between two known nuclides, the
1157 keV gamma ray, and the threshold of Ca-44(p,n).
Also the table of the beta lesson for F-18, Ga-68, Rb-82, Cu-64 and Zr-89:
ENSDF energies and the review ranges in water (Conti & Eriksson 2016).

Outputs: expected/we2_positrons.txt, diagrams/data/ch03-positrons.csv
"""
from __future__ import annotations

import common
from common import data, model, R, Report, write_csv

NUCS = [("F-18", "O-18"), ("Ga-68", "Zn-68"), ("Rb-82", "Kr-82"),
        ("Cu-64", "Ni-64"), ("Zr-89", "Y-89")]


# [start: solve]
def positron_row(nuc: str, daughter: str) -> list:
    bp = data.nuc(nuc)["beta_plus"]
    rng = data.nuc(nuc)["range_water_mm"]
    q_ec = model.q_ec(nuc, daughter) * 1000                 # keV
    return [nuc, bp["intensity"] / 100.0, bp["mean_keV"],
            bp["endpoint_keV"], bp["mean_keV"] / bp["endpoint_keV"],
            q_ec, rng["mean"], rng["max"]]


def sc44(r: Report) -> None:
    n, d = data.nuc("Sc-44"), "Ca-44"
    bp, gam = n["beta_plus"], n["gammas"][0]
    q = model.q_ec("Sc-44", d) * 1000
    ticket = 2 * data.constant("me_c2_MeV") * 1000
    r.line("Sc-44, an offer")
    r.kv("Q_EC from masses", q, ".1f", "keV")
    r.kv("end point after the 1157 keV level", q - ticket - gam["E_keV"],
         ".1f", "keV")
    r.kv("end point in ENSDF", bp["endpoint_keV"], ".1f", "keV")
    r.kv("mean over end point", bp["mean_keV"] / bp["endpoint_keV"], ".3f")
    a, b = (data.nuc(x) for x in ("Zr-89", "Ga-68"))
    e0, e1 = a["beta_plus"]["mean_keV"], b["beta_plus"]["mean_keV"]
    r0, r1 = a["range_water_mm"]["mean"], b["range_water_mm"]["mean"]
    r.kv("mean range, between Zr-89 and Ga-68",
         r0 + (bp["mean_keV"] - e0) / (e1 - e0) * (r1 - r0), ".2f", "mm")
    i18 = data.nuc("F-18")["beta_plus"]["intensity"]
    r.kv("MBq for the positrons of 1 MBq F-18", i18 / bp["intensity"], ".3f")
    rows = []
    for x in ("F-18", "Ga-68", "Sc-44", "Cu-64"):
        left = 2 ** (-4 / data.half_life(x, "h"))
        pos = data.nuc(x)["beta_plus"]["intensity"] / 100
        rows.append([x, pos, left, pos * left])
    r.table(["nuclide", "e+/decay", "left after 4 h", "e+ per start MBq"],
            rows, ["s", ".3f", ".3f", ".3f"])
    r.kv("annihilation photons in 100 decays", 2 * bp["intensity"], ".0f")
    r.kv("1157 keV photons in 100 decays", gam["I_pct"], ".0f")
    rx = R("Ca-44", "p", ["n"], "Sc-44")
    r.kv("Q of Ca-44(p,n)", rx.q(), ".3f", "MeV")
    r.kv("threshold", model.reaction_threshold(rx), ".2f", "MeV")
    vc = model.coulomb_barrier(1, 1, 20, 44,
                               data.reg("nuclear_models.r0_charge_fm"))
    r.kv("barrier p + Ca-44, laboratory, r0 = 1.2 fm",
         vc * (1 + model.mass_mev("H-1") / model.mass_mev("Ca-44")), ".2f",
         "MeV")
    r.line()
# [end: solve]


def main() -> None:
    rows = [positron_row(n, d) for n, d in NUCS]
    r = Report()
    sc44(r)
    r.line("Positron emission of five PET nuclides (ENSDF; ranges in water")
    r.line("from Conti & Eriksson 2016, review values)")
    r.line()
    r.table(["nuclide", "e+/decay", "E_mean", "E_max", "mean/max",
             "Q_EC keV", "R_mean", "R_max"],
            rows, ["s", ".4f", ".1f", ".1f", ".3f", ".1f", ".1f", ".1f"])
    r.line("(energies in keV, ranges in mm)")
    r.line()
    f18 = rows[0]
    r.line("Relative to F-18")
    rel = [[x[0], x[2] / f18[2], x[6] / f18[6], x[1] / f18[1]]
           for x in rows]
    r.table(["nuclide", "E_mean ratio", "R_mean ratio", "e+ ratio"], rel,
            ["s", ".2f", ".2f", ".3f"])
    r.line()
    r.line("Positrons emitted per second by 1 MBq")
    for x in rows:
        r.kv(x[0], x[1] * 1e6, ".3e", "e+/s")
    r.save("companion/ch03/expected/we2_positrons.txt")
    write_csv("diagrams/data/ch03-positrons.csv",
              ["k", "emean", "emax", "rmean", "rmax"],
              [[i + 1, x[2], x[3], x[6], x[7]] for i, x in enumerate(rows)])


if __name__ == "__main__":
    main()
