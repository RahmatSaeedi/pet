"""Chapter 2 lessons (sec-ch02-b-annihilation, sec-ch02-c-attenuation,
sec-ch02-c-scatter): the annihilation photons, their acollinearity, Compton
scattering, attenuation in water and in two scintillators, and the share
of the photopeak inside two published energy windows.

Inputs: m_e c^2 (CODATA 2018), NIST mu/rho at 0.5/0.6 MeV (nuclear.d/ch02,
photon_attenuation), CIAAW atomic weights, LBNL crystal densities, the
Moses and Shibuya blur coefficients, the Vision ring diameter and windows,
the Discovery MI energy resolution (all tag a or b).
"""
from __future__ import annotations

import math

import numpy as np

import model
from inputs import data, C_LIGHT
from homayoun.report import Report, write_csv

LSO = {"Lu": 2, "Si": 1, "O": 5}
BGO = {"Bi": 4, "Ge": 3, "O": 12}


def mu_rho_511(name: str) -> float:
    """mu/rho (cm2/g) at 511 keV, log-log between 0.5 and 0.6 MeV."""
    pa = data.nuclear()["photon_attenuation"]
    (e1, e2), (y1, y2) = pa["energies_MeV"], pa["mu_rho_cm2_g"][name]
    return model.loglog(0.511, e1, e2, y1, y2)


def crystal_mu(formula: dict, density: float):
    """(mass fractions, mu/rho, mu) of a scintillator at 511 keV."""
    aw = {k: v["value"] for k, v in data.nuclear()["atomic_weight"].items()}
    w = model.mass_fractions(formula, aw)
    mr = model.mixture_mu_rho(w, {el: mu_rho_511(el) for el in formula})
    return w, mr, mr * density


# [start: solve]
def solve():
    mec2 = 1000.0 * data.constant("me_c2_MeV")                 # keV
    k_m = data.reg("pet_physics.acol_moses_per_D")
    k_s = data.reg("pet_physics.acol_shibuya_per_D")
    d_mm = 10.0 * data.reg("pet_scanners.vision_ring_cm")
    delta = model.acollinearity_angle(k_m)                     # rad FWHM
    pt = delta * mec2                                          # keV (p_T c)
    t_el = pt * pt / (2.0 * mec2) * 1000.0                     # eV
    rho_w = data.reg("materials06.water_density_20C")
    mu_w = mu_rho_511("water") * rho_w
    w_lso, mr_lso, mu_lso = crystal_mu(LSO, data.reg("pet_materials.density_LSO"))
    w_bgo, mr_bgo, mu_bgo = crystal_mu(BGO, data.reg("pet_materials.density_BGO"))
    return dict(mec2=mec2, delta=delta, pt=pt, t_el=t_el, d_mm=d_mm,
                blur_m=k_m * d_mm, blur_s=k_s * d_mm, delta_s=4 * k_s,
                mu_w=mu_w, mr_w=mu_rho_511("water"), mr_lso=mr_lso,
                mu_lso=mu_lso, w_lso=w_lso, mr_bgo=mr_bgo, mu_bgo=mu_bgo,
                w_bgo=w_bgo)
# [end: solve]


def main():
    s = solve()
    r = Report()
    r.line("Annihilation at rest")
    r.kv("photon energy m_e c^2", s["mec2"], ".3f", "keV")
    r.kv("acollinearity, Moses k = 0.0022", s["delta"], ".4f", "rad FWHM")
    r.kv("  same in degrees", math.degrees(s["delta"]), ".3f", "deg")
    r.kv("  p_T c of the pair", s["pt"], ".2f", "keV")
    r.kv("  electron energy for that p_T", s["t_el"], ".1f", "eV")
    r.kv("acollinearity, Shibuya k", math.degrees(s["delta_s"]), ".3f", "deg")
    r.kv("blur at centre, Vision D", s["d_mm"], ".0f", "mm")
    r.kv("  Moses", s["blur_m"], ".2f", "mm")
    r.kv("  Shibuya", s["blur_s"], ".2f", "mm")
    r.kv("light crossing time D/c", s["d_mm"] / 1000 / C_LIGHT * 1e9, ".2f",
         "ns")
    r.kv("path of light in 1 ns", C_LIGHT * 1e-9 * 100, ".2f", "cm")
    r.line()
    r.line("Compton scattering of a 511 keV photon")
    rows = []
    for deg in (0, 10, 20, 30, 45, 60, 90, 120, 180):
        e = model.compton_energy(511.0, math.radians(deg), s["mec2"])
        rows.append([deg, e, 511.0 - e])
    r.table(["theta deg", "E' keV", "lost keV"], rows, ["d", ".1f", ".1f"])
    for key, name in (("vision_energy_window_keV", "Vision"),
                      ("dmi_energy_window_keV", "Discovery MI")):
        lo, hi = data.reg("pet_scanners." + key)
        th = math.degrees(model.compton_angle(511.0, lo, s["mec2"]))
        r.kv(f"{name} window {lo}-{hi} keV: max angle", th, ".1f", "deg")
    res = data.reg("pet_scanners.dmi_energy_resolution")
    fw = res * 511.0
    r.kv("photopeak FWHM at 9.55 %", fw, ".1f", "keV")
    for key, name in (("vision_energy_window_keV", "Vision"),
                      ("dmi_energy_window_keV", "Discovery MI")):
        lo, hi = data.reg("pet_scanners." + key)
        r.kv(f"photopeak share inside {name} window",
             model.gauss_fraction(lo, hi, 511.0, fw), ".4f")
    lo = data.reg("pet_scanners.vision_energy_window_keV")[0]
    r.kv("(511 - 435) / sigma", (511.0 - lo) / (fw / model.FWHM_PER_SIGMA),
         ".2f")
    r.line()
    r.line("Attenuation at 511 keV (NIST mu/rho, log-log interpolation)")
    r.table(["material", "mu/rho cm2/g", "rho g/cm3", "mu 1/cm", "1/mu cm"],
            [["water", s["mr_w"], data.reg("materials06.water_density_20C"),
              s["mu_w"], 1 / s["mu_w"]],
             ["LSO", s["mr_lso"], data.reg("pet_materials.density_LSO"),
              s["mu_lso"], 1 / s["mu_lso"]],
             ["BGO", s["mr_bgo"], data.reg("pet_materials.density_BGO"),
              s["mu_bgo"], 1 / s["mu_bgo"]]],
            ["s", ".4f", ".3f", ".4f", ".3f"])
    r.line("LSO mass fractions: " + ", ".join(
        f"{k} {v:.4f}" for k, v in s["w_lso"].items()))
    r.line("BGO mass fractions: " + ", ".join(
        f"{k} {v:.4f}" for k, v in s["w_bgo"].items()))
    r.line()
    r.table(["water x cm", "one photon", "pair (chord x)"],
            [[x, math.exp(-s["mu_w"] * x), model.pair_survival(s["mu_w"], x)]
             for x in (10, 20, 30, 40)], ["d", ".4f", ".4f"])
    r.line("one photon: e^-mu x ; pair: both photons along a chord of x cm")
    r.line()
    r.table(["crystal mm", "P(LSO)", "P(BGO)"],
            [[t, model.interaction_probability(s["mu_lso"], t / 10),
              model.interaction_probability(s["mu_bgo"], t / 10)]
             for t in (10, 15, 20, 25, 30)], ["d", ".3f", ".3f"])
    r.save("companion/ch02/expected/photons.txt")

    th = np.linspace(0, 180, 181)
    e = model.compton_energy(511.0, np.radians(th), s["mec2"])
    write_csv("diagrams/data/ch02-compton.csv", ["theta", "E"],
              [[a, b] for a, b in zip(th, e)])


if __name__ == "__main__":
    main()
