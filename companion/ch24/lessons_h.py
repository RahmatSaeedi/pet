"""Chapter 24, group h (stainless steels): outputs of lessons h-steels and
h-helium and the plot data of figure ch24-nickel (if drawn).

Flux conventions (Chapter 6, D-904): thermal rates use 2200 m/s cross
sections with the conventional thermal flux phi_th = n v0 of the teaching
positions (common.position_phi_th: Ch 10 for trap and in-core, Ch 6 otherwise); the fast (n,alpha) rate of Ni-58 uses the
core-average fast spectrum model of lesson c-dpa.

    python companion/ch24/lessons_h.py
"""
from __future__ import annotations

import math

import numpy as np

from common import R, Report, write_csv, model, nuc, core_fast_spectrum, ds2_year, position_phi_th
from lessons_g import RG

SEC_A = 365.25 * 86400.0


def steel_atoms(comp_wt: dict[str, float]) -> dict[str, float]:
    """Atom fractions from weight percent (Fe balance)."""
    aw = RG("materials24.atomic_weights_steel")
    w = dict(comp_wt)
    w["Fe"] = 100.0 - sum(w.values())
    mol = {e: w[e] / aw[e] for e in w}
    tot = sum(mol.values())
    return {e: v / tot for e, v in mol.items()}, w


def sigma_a_alloy(rho: float, w: dict[str, float]) -> dict[str, float]:
    """Partial macroscopic absorption (1/cm) of each element."""
    aw = RG("materials24.atomic_weights_steel")
    sa = RG("materials24.sears_steel_elements")
    return {e: rho * w[e] / 100.0 / aw[e] * model.N_A * sa[e] * model.BARN for e in w}


def ss_k293() -> float:
    c = R("materials24.ss304_nist_k")
    x = math.log10(293.0)
    return 10 ** sum(a * x ** i for i, a in enumerate(c))


def lesson_steels() -> Report:
    comp = RG("ch24.steel_nominal")
    prop = RG("materials24.ss_composition")
    frac, w = steel_atoms(comp)
    parts = sigma_a_alloy(prop["rho"], w)
    s_ss = sum(parts.values())
    n_al = model.number_density(R("materials06.density_Al"), nuc()["atomic_weight"]["Al"]["value"])
    s_al = model.macro(n_al, nuc()["neutron_xs"]["nuclides"]["Al-27"]["sigma_a"]["value"])
    t_clad = R("hrr.clad_thickness") / 10.0
    r = Report()
    r.line("Lesson h-steels: thermal absorption of 304L against aluminium")
    r.kv("304L density (bulletin)", prop["rho"], ".2f", "g/cm3")
    rows = [[e, w[e], frac[e], parts[e], parts[e] / s_ss] for e in ("Fe", "Cr", "Ni", "Mn", "Si", "C")]
    r.table(["element", "wt %", "atom frac", "Sigma_a 1/cm", "share"], rows,
            ["", ".2f", ".4f", ".5f", ".3f"])
    r.kv("Sigma_a 304L (nominal)", s_ss, ".4f", "1/cm")
    r.kv("Sigma_a aluminium", s_al, ".5f", "1/cm")
    r.kv("ratio steel / aluminium", s_ss / s_al, ".2f")
    r.kv("clad thickness (benchmark)", t_clad * 10, ".2f", "mm")
    r.kv("absorbed in one Al clad, normal", 1 - math.exp(-s_al * t_clad), ".5f")
    r.kv("absorbed in one steel clad, normal", 1 - math.exp(-s_ss * t_clad), ".5f")
    r.kv("304 conductivity at 293 K (NIST)", ss_k293(), ".1f", "W/(m K)")
    # range of the specification: Ni 8 and 12, Cr 18 and 20
    for ni, cr in ((8.0, 18.0), (12.0, 20.0)):
        c2 = dict(comp, Ni=ni, Cr=cr)
        _, w2 = steel_atoms(c2)
        r.kv(f"Sigma_a with Ni {ni:.0f}, Cr {cr:.0f} wt %", sum(sigma_a_alloy(prop["rho"], w2).values()), ".4f", "1/cm")
    # an element outside the list: 10 ppm (mass) of boron (Sears 767 b)
    b = nuc()["neutron_xs"]["elements"]["B"]["sigma_a"]
    s_b = prop["rho"] * 10e-6 / nuc()["atomic_weight"]["B"]["value"] * model.N_A * b * model.BARN
    s_ni1 = parts["Ni"] / w["Ni"]                      # one wt % of nickel
    r.kv("10 ppm boron: Sigma_a", s_b, ".5f", "1/cm")
    r.kv("  same as wt % of nickel", s_b / s_ni1, ".2f", "%")
    return r


def lesson_helium() -> tuple[Report, dict]:
    ni = RG("materials24.ni_thermal")
    comp = RG("ch24.steel_nominal")
    frac, w = steel_atoms(comp)
    x58 = frac["Ni"] * nuc()["abundance"]["Ni-58"]["value"] / 100.0
    s58 = ni["Ni58_g"]
    s59a = ni["Ni59_a"]
    s59 = ni["Ni59_g"] + ni["Ni59_a"] + ni["Ni59_p"]
    pos = R("spectra06.positions"); phis = position_phi_th()   # trap, in-core: Ch 10; others: Ch 6
    y = ds2_year()
    r = Report()
    r.line("Lesson h-helium: helium from the nickel two-step chain in 304L")
    r.kv("Ni atom fraction (nominal 304L)", frac["Ni"], ".4f")
    r.kv("Ni-58 atom fraction", x58, ".4f")
    r.kv("sigma Ni-58(n,g)", s58, ".2f", "b")
    r.kv("sigma Ni-59 total absorption", s59, ".2f", "b")
    r.kv("sigma Ni-59(n,alpha)", s59a, ".2f", "b")
    rows = []
    for fl in (1e21, 1e22, 1e23):
        phi = 1e14
        t = fl / phi
        exact = float(model.ni_two_step_he(s58, s59, s59a, phi, np.array([t]))[0])
        small = model.ni_two_step_small(s58, s59a, fl)
        rows.append([fl, exact * x58 * 1e6, small * x58 * 1e6, small / exact])
    r.table(["fluence", "He appm", "quadratic appm", "quad/exact"], rows,
            [".0e", ".2f", ".2f", ".3f"])
    r.kv("Ni-59 burn fluence 1/sigma59", 1 / (s59 * 1e-24), ".3e", "n/cm2")
    # fast Ni-58(n,alpha) in the core spectrum
    nd = nuc()["endf_ch24"]["Ni-58"]
    fs = core_fast_spectrum("bol")
    r_fast = model.dpa_rate(np.array(nd["mt107_b"]), fs["total"])
    r.kv("fast Ni-58(n,alpha) rate per Ni-58", r_fast, ".3e", "1/s")
    rows = []
    for name, phi in zip(pos[:3], phis[:3]):
        fl_a = phi * y["fpd_per_year"] * 86400
        he_a = []
        for yrs in (1, 20):
            t = yrs * y["fpd_per_year"] * 86400
            he_a.append(float(model.ni_two_step_he(s58, s59, s59a, phi, np.array([t]))[0]) * x58 * 1e6)
        rows.append([name, phi, fl_a, he_a[0], he_a[1]])
    r.table(["position", "phi_th", "fluence/a", "He 1 a", "He 20 a"], rows,
            ["", ".3e", ".2e", ".3f", ".1f"])
    r.kv("fast He in core, 1 a (x58 r t)", r_fast * x58 * y["fpd_per_year"] * 86400 * 1e6, ".3f", "appm")
    # boron impurity
    b_ppm = RG("ch24.steel_boron_ppm")
    ab10 = RG("materials24.b10_abundance_ncnr") / 100.0
    aw = RG("materials24.atomic_weights_steel")
    m_avg = sum(w[e] for e in w) / sum(w[e] / aw[e] for e in w)
    x_b10 = b_ppm * 1e-6 * m_avg / nuc()["atomic_weight"]["B"]["value"] * ab10
    s_b = nuc()["neutron_xs"]["nuclides"]["B-10"]["std2017"]["n_alpha_total"]
    r.kv("mean atomic mass of the steel", m_avg, ".3f", "g/mol")
    r.kv("B-10 atom fraction (10 wppm B)", x_b10, ".3e")
    r.kv("He when all B-10 has burned", x_b10 * 1e6, ".2f", "appm")
    tau = 1 / (s_b * 1e-24 * phis[0])
    r.kv("B-10 burn time 1/(sigma phi), trap", tau / 86400, ".2f", "d")
    # plot data: He appm vs thermal fluence (exact and quadratic)
    fls = np.logspace(19, 23.5, 60)
    write_csv("diagrams/data/ch24-nickel.csv", ["fluence", "exact", "quadratic"],
              [[f, float(model.ni_two_step_he(s58, s59, s59a, 1e14, np.array([f / 1e14]))[0]) * x58 * 1e6,
                model.ni_two_step_small(s58, s59a, f) * x58 * 1e6] for f in fls])
    return r, {}


if __name__ == "__main__":
    lesson_steels().save("companion/ch24/expected/l_steel.txt")
    rep, _ = lesson_helium()
    rep.save("companion/ch24/expected/l_ni_helium.txt")
