"""Lessons 15-c: means of control, absorber materials, blackness of a blade.

Outputs l_means.txt, l_materials.txt, l_black.txt and the plot data
diagrams/data/ch15-blackness.csv.
"""
from __future__ import annotations

import math

import numpy as np

from common import R, model, cores, Report, write_csv, nuc

GROUPS = ["1 fast", "2 fast", "3 epi", "4 epi", "5 thermal"]


def alloy():
    """Number densities (1/cm3) of the Ag-In-Cd nuclides (benchmark data)."""
    w = R("hrr_control15.agincd_weight_fractions")
    rho = R("hrr_control15.agincd_density")
    aw = nuc()["atomic_weight"]
    ab = nuc()["abundance"]
    n_ag = model.number_density(rho, w["Ag"], aw["Ag"]["value"])
    n_in = model.number_density(rho, w["In"], aw["In"]["value"])
    n_cd = model.number_density(rho, w["Cd"], aw["Cd"]["value"])
    dens = {"Ag-107": n_ag * ab["Ag-107"]["value"] / 100,
            "Ag-109": n_ag * ab["Ag-109"]["value"] / 100,
            "In-113": n_in * ab["In-113"]["value"] / 100,
            "In-115": n_in * ab["In-115"]["value"] / 100,
            "Cd": n_cd}
    return n_ag, n_in, n_cd, dens


def sigma_groups(dens):
    xs = R("hrr_control15.agincd_sigma_a_5g")
    per = {k: [dens[k] * s * model.BARN for s in xs[k]] for k in dens}
    tot = [sum(per[k][g] for k in per) for g in range(5)]
    return per, tot


def main():
    geo = R("hrr_control15.blade_geometry_mm")
    t_abs = geo["absorber"] / 10.0
    width = geo["width"] / 10.0
    px, py = 8.1, 7.7
    cell = px * py
    n_ag, n_in, n_cd, dens = alloy()
    per, tot = sigma_groups(dens)

    # ---------------------------------------------------------------- means
    r = Report()
    r.kv("blade absorber, width x thickness", f"{width:.2f} x {t_abs:.2f} cm")
    r.kv("absorber area, two blades", 2 * width * t_abs, ".3f", "cm2")
    r.kv("lattice cell 8.1 x 7.7", cell, ".2f", "cm2")
    r.kv("absorber volume fraction", 2 * width * t_abs / cell, ".4f")
    r.kv("thermal Sigma_a of the alloy", tot[4], ".3f", "1/cm")
    r.kv("smeared as if transparent", tot[4] * 2 * width * t_abs / cell, ".4f", "1/cm")
    surf = 2 * 2 * width                      # two faces of two blades, per cm height
    r.kv("blade faces per cm of height", surf, ".1f", "cm")
    r.kv("black: S/(4V), surface current", surf / (4 * cell), ".4f", "1/cm")
    r.kv("Ch 11 tuned thermal value", R("ch11.rod_dsa")[1], ".4f", "1/cm")  # A-203
    r.save("companion/ch15/expected/l_means.txt")

    # ---------------------------------------------------------------- materials
    r = Report()
    r.line("Ag-In-Cd (80.5/14.6/4.9 w/o, 9.32 g/cm3), number densities 1/cm3")
    r.kv("Ag", n_ag, ".4e")
    r.kv("In", n_in, ".4e")
    r.kv("Cd", n_cd, ".4e")
    r.line()
    r.line("Sigma_a by group (1/cm), ANL 5-group sigma (TECDOC-643 Table 16)")
    r.table(["group", "Ag-107", "Ag-109", "In-113", "In-115", "Cd", "total",
             "1/Sigma cm"],
            [[GROUPS[g], per["Ag-107"][g], per["Ag-109"][g], per["In-113"][g],
              per["In-115"][g], per["Cd"][g], tot[g], 1 / tot[g]] for g in range(5)],
            ["s", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f", ".3f"])
    r.line()
    sh = R("hrr_control15.agincd_thermal_share_leu")
    tsum = sum(sh.values())
    r.line("group-5 shares of the blade's thermal absorption")
    r.table(["nuclide", "N sigma / total", "ANL MC (LEU)"],
            [[k, per[k][4] / tot[4], sh[k] / tsum] for k in ["Ag-107", "Ag-109", "In-115", "Cd"]],
            ["s", ".3f", ".3f"])
    allsh = R("hrr_control15.absorption_shares_leu")["AgInCd"]
    r.kv("ANL: thermal (group 5) share of all", tsum / sum(allsh.values()), ".3f")
    r.line()
    # B4C, natural boron with the teaching B-10 fraction A-281
    aw = nuc()["atomic_weight"]
    m_b4c = 4 * aw["B"]["value"] + aw["C"]["value"]
    n_b = 4 * R("hrr_control15.b4c_density") * model.N_A / m_b4c
    n_b10 = n_b * R("ch15.b10_fraction")
    s_b10 = R("hrr_control15.b10_sigma_a_5g")
    r.kv("B4C: B-10 atoms per cm3", n_b10, ".4e")
    r.kv("B4C thermal Sigma_a (group 5)", n_b10 * s_b10[4] * model.BARN, ".2f", "1/cm")
    r.kv("B4C group-4 Sigma_a", n_b10 * s_b10[3] * model.BARN, ".2f", "1/cm")
    r.line()
    # burnout of the absorber at the blade surface (teaching flux A-282)
    ab = R("ch15.absorber_burn")
    phi = ab["phi_th"]
    sec_a = ab["full_power_days_per_year"] * 86400
    xs = R("hrr_control15.agincd_sigma_a_5g")
    cd113 = xs["Cd"][4] / (nuc()["abundance"]["Cd-113"]["value"] / 100)
    rows = []
    for name, s in [("Cd-113", cd113), ("In-115", xs["In-115"][4]),
                    ("Ag-109", xs["Ag-109"][4]), ("Ag-107", xs["Ag-107"][4])]:
        tau = 1 / (s * model.BARN * phi) / 86400
        rows.append([name, s, tau, model.burned_fraction(s, phi, sec_a)])
    r.line("Surface layer, group-5 flux 1e14 (teaching), 250 full-power d/a")
    r.table(["nuclide", "sigma5 b", "1/(sigma phi) d", "burned in 1 a"],
            rows, ["s", ".1f", ".1f", ".3f"])
    r.save("companion/ch15/expected/l_materials.txt")

    # ---------------------------------------------------------------- blackness
    a_heu = R("hrr_control15.a_values_heu_agincd")
    a_leu = R("hrr_control15.a_values_leu")["AgInCd"]
    r = Report()
    r.kv("absorber thickness t", t_abs, ".2f", "cm")
    r.table(["group", "tau", "E3", "E4", "T=2E3", "a diff", "a ANL eq",
             "ANL HEU"],
            [[GROUPS[g], tot[g] * t_abs, model.E(3, tot[g] * t_abs),
              model.E(4, tot[g] * t_abs), model.transmission_isotropic(tot[g] * t_abs),
              model.a_marshak(tot[g] * t_abs), model.a_anl(tot[g] * t_abs), a_heu[g]]
             for g in range(5)],
            ["s", ".4f", ".4f", ".4f", ".4f", ".3f", ".3f", ".3f"])
    r.line()
    r.kv("black limits: a diff, a ANL", f"{2 / 3:.4f}, 0.7104")
    D2 = cores.c11.cfe(R("ch11.cfe_burnup_pct")).D[1]   # Ch 11 control element
    lam = a_leu[4] / (1 / (3 * D2))
    r.kv("CFE thermal D2 (Ch 11 WE 11-6)", D2, ".4f", "cm")
    r.kv("thermal lambda = a / Sigma_tr (LEU)", lam, ".3f", "cm")
    r.line()
    b4c = R("hrr_control15.a_values_leu")["B4C"]
    r.line("ANL a, fresh LEU core (TECDOC-643 Table 19)")
    r.table(["group", "Ag-In-Cd", "B4C"],
            [[GROUPS[g], a_leu[g], b4c[g]] for g in (2, 3, 4)], ["s", ".3f", ".3f"])
    r.save("companion/ch15/expected/l_black.txt")

    taus = np.logspace(-3, 1.3, 120)
    write_csv("diagrams/data/ch15-blackness.csv", ["tau", "T", "adiff", "aanl"],
              [[t, model.transmission_isotropic(t), min(model.a_marshak(t), 2000.0),
                min(model.a_anl(t), 2000.0)] for t in taus])
    write_csv("diagrams/data/ch15-blackness-pts.csv", ["tau", "a"],
              [[tot[g] * t_abs, a_heu[g]] for g in range(5)])


if __name__ == "__main__":
    main()
