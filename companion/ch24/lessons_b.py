"""Chapter 24, group b (materials and the language of properties): outputs of
lessons b-roles, b-mechanics, b-crystals.

    python companion/ch24/lessons_b.py
"""
from __future__ import annotations

import math

from common import R, Report, model, read_kv, nuc, owner_handover

CH06_MEAT = "companion/ch06/expected/we4_meat.txt"


def nist_log_fit(coeffs: list[float], t_k: float) -> float:
    """NIST cryogenic log fit: log10 y = sum a_i (log10 T)^i."""
    x = math.log10(t_k)
    return 10.0 ** sum(a * x ** i for i, a in enumerate(coeffs))


def poly(coeffs: list[float], t_k: float) -> float:
    return sum(a * t_k ** i for i, a in enumerate(coeffs))


def expansion_coeff(coeffs: list[float], t_k: float) -> float:
    """alpha (1/K) from the NIST fit y = 1e5 (L - L293)/L293 = poly(T)."""
    d = sum(i * a * t_k ** (i - 1) for i, a in enumerate(coeffs) if i > 0)
    return d * 1e-5


def alloy_sigma_a(rho: float, comp_wt: dict[str, float], base: str) -> float:
    """Sigma_a (1/cm) of an alloy: listed elements at their wt %, base the rest."""
    sa = R("materials24.sears_elements")
    aw = nuc()["atomic_weight"]
    molar = {"Mg": 24.305, "Mn": 54.938, "Cr": 51.996, "Fe": 55.845, "Mo": 95.95}
    def m(el):
        return aw[el]["value"] if el in aw else molar[el]
    parts = {el: (w / 100.0, m(el), sa[el]) for el, w in comp_wt.items()}
    parts[base] = (1.0 - sum(w for w, _, _ in parts.values()), m(base), sa[base])
    return model.mixture_sigma_a(rho, parts)


def roles() -> Report:
    r = Report()
    r.line("Lesson b-roles: thermal absorption of candidate cladding metals")
    mid = R("ch24.alloy_midpoints")
    rho_al = R("materials06.density_Al")
    s_al = alloy_sigma_a(rho_al, {}, "Al")
    s_6061 = alloy_sigma_a(rho_al, mid["al6061"], "Al")
    ss = R("materials24.ss304l")
    s_304 = alloy_sigma_a(ss["density"], {k: v for k, v in R("ch24.steel_nominal").items()
                                          if k in ("Cr", "Ni", "Mn", "Si")}, "Fe")
    s_zr = alloy_sigma_a(R("materials06.density_Zr"), {}, "Zr")
    rows = [["Al (pure)", rho_al, s_al], ["6061", rho_al, s_6061],
            ["Zr (pure)", R("materials06.density_Zr"), s_zr], ["304L", ss["density"], s_304]]
    r.table(["metal", "rho g/cm3", "Sigma_a 1/cm"], rows, ["", ".3f", ".5f"])
    f_meat = read_kv(CH06_MEAT, "cell volume fraction meat")
    f_clad = read_kv(CH06_MEAT, "cell volume fraction clad")
    f_w = read_kv(CH06_MEAT, "cell volume fraction water")
    s_meat, s_w = 1.579, 0.02209      # Ch 6 we4_meat region table (meat, H2O 38 C)
    r.kv("cell fractions meat/clad/water", f"{f_meat:.4f}/{f_clad:.4f}/{f_w:.4f}")
    rows = []
    for name, sc in (("Al", s_al), ("6061", s_6061), ("Zr", s_zr), ("304L", s_304)):
        tot = f_meat * s_meat + f_clad * sc + f_w * s_w
        rows.append([name, f_clad * sc, f_clad * sc / tot, f_meat * s_meat / tot])
    r.table(["clad", "f Sigma_a clad", "clad share", "meat share"], rows,
            ["", ".5f", ".4f", ".4f"])
    r.line("flat flux, thermal 2200 m/s values; meat and water from Chapter 6")
    return r


def mechanics() -> Report:
    r = Report()
    r.line("Lesson b-mechanics: 6061-T6 at 293 K and a restrained part")
    fits = R("materials24.al6061_nist_fits")
    t = 293.0
    e_gpa = poly(fits["E_GPa_coeffs"], t)
    alpha = expansion_coeff(fits["expansion_1e5_coeffs"], t)
    k = nist_log_fit(fits["k_log_coeffs"], t)
    nu = R("materials24.al6061_poisson")
    al = R("materials24.al6061_t6")
    dT = R("ch24.restrained_dT")
    r.kv("Young's modulus E (NIST fit)", e_gpa, ".2f", "GPa")
    r.kv("expansion coefficient alpha", alpha, ".4e", "1/K")
    r.kv("thermal conductivity k", k, ".1f", "W/(m K)")
    r.kv("Poisson's ratio", nu, ".2f")
    r.kv("yield / ultimate strength", f"{al['yield_MPa']} / {al['uts_MPa']} MPa")
    r.kv("elastic strain at yield", al["yield_MPa"] / (e_gpa * 1e3), ".5f")
    s1 = model.thermal_stress(e_gpa * 1e3, alpha, dT, nu, biaxial=False)
    s2 = model.thermal_stress(e_gpa * 1e3, alpha, dT, nu, biaxial=True)
    r.kv(f"restrained bar, dT = {dT} K", s1, ".1f", "MPa")
    r.kv(f"restrained plate (biaxial), dT = {dT} K", s2, ".1f", "MPa")
    r.kv("dT that reaches yield (biaxial)", al["yield_MPa"] * (1 - nu) / (e_gpa * 1e3 * alpha), ".0f", "K")
    h19 = owner_handover(19)
    clad_drop = h19["qpp_mean_W_m2"] * h19["R_clad_m2K_W"]
    r.kv("clad drop at mean flux (Ch 19)", clad_drop, ".3f", "K")
    r.kv("half of it as a biaxial stress", model.thermal_stress(e_gpa * 1e3, alpha, clad_drop / 2, nu), ".2f", "MPa")
    return r


def crystals() -> Report:
    r = Report()
    r.line("Lesson b-crystals: vacancies and Arrhenius in aluminium")
    v = R("materials24.al_vacancy_eV")
    rows = []
    for tc in (40.0, 100.0, 300.0, 600.0):
        tk = tc + 273.15
        rows.append([tc, model.vacancy_fraction(v["formation"], tk),
                     math.exp(-v["migration"] / (model.K_B * tk))])
    r.table(["T C", "c_v", "exp(-E_m/kT)"], rows, [".0f", ".3e", ".3e"])
    ratio = math.exp(-v["migration"] / (model.K_B * 373.15)) / math.exp(-v["migration"] / (model.K_B * 313.15))
    r.kv("jump-rate ratio 100 C / 40 C", ratio, ".1f")
    q = model.activation_energy(1.0, 313.15, ratio, 373.15)
    r.kv("Q back from the two rates", q, ".4f", "eV")
    tm = R("materials24.al_melting_C") + 273.15
    r.kv("Al melting point", tm, ".2f", "K")
    for tc in (40.0, 60.0, 100.0):
        r.kv(f"homologous T/T_m at {tc:.0f} C", model.homologous(tc + 273.15, tm), ".3f")
    ss = R("materials24.ss304l")["melting_C"][0] + 273.15
    be = R("materials24.be_materion")["solidus_C"] + 273.15
    r.kv("304L at 60 C (solidus 1399 C)", model.homologous(333.15, ss), ".3f")
    r.kv("Be at 60 C (solidus 1287 C)", model.homologous(333.15, be), ".3f")
    return r


if __name__ == "__main__":
    roles().save("companion/ch24/expected/l_roles.txt")
    mechanics().save("companion/ch24/expected/l_mechanics.txt")
    crystals().save("companion/ch24/expected/l_crystals.txt")
