"""Lessons e-image, e-flux and f-tube: neutron radiography (contrast, L/D, flux
at the image plane, unsharpness, exposure) and the beam tube (aperture,
tube length, a bismuth gamma filter).

Cross sections: Lamarsh Table II.3 (Chapter 7 data) for water and aluminium
and cadmium, NIST NCNR / NIST XrayMassCoef for bismuth (data/nuclear.d/ch31.yml).
The inlet flux is the Chapter 26 graphite-row phi_th (read by name).
Outputs: expected/l_e_image.txt, l_e_flux.txt, l_f_tube.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, data, load, m

m6 = load(6, "model")


def lamarsh(el):
    d = data.nuclear()["diffusion_data"]["elements_2200"][el]
    return d["N"] * (d["sigma_a"] + d["sigma_s"]), d["N"] * d["sigma_a"], d["N"] * d["sigma_s"]


# [start: image]
def contrast(sigma_cm, t_cm):
    """C = 1 - e^{-Sigma t}: fractional drop of the beam behind an object."""
    return 1.0 - math.exp(-sigma_cm * t_cm)
# [end: image]


def image():
    r = c.reg("radiography")
    rep = Report()
    rows = []
    for el, nm in (("H2O", "water"), ("Al", "aluminium"), ("Cd", "cadmium")):
        st, sa, ss = lamarsh(el)
        rows.append([nm, st, sa, ss, 1 / st])
    rep.table(["material", "Sigma_t /cm", "Sigma_a", "Sigma_s", "1/Sigma_t cm"],
              rows, ["s", ".4f", ".5f", ".4f", ".4f"])
    rep.line("Sigma = N (sigma_a + sigma_s), Lamarsh Table II.3 at 2200 m/s;")
    rep.line("water per molecule (sigma_s 103 b): the measured thermal")
    rep.line("value, between the Chapter 6 free (45 b) and bound (167 b)")
    rep.line()
    sw, _, _ = lamarsh("H2O")
    sal, _, _ = lamarsh("Al")
    scd, _, _ = lamarsh("Cd")
    rep.line("primary-beam transmission e^{-Sigma t} (no scattered neutrons)")
    rows = [["water", r["sample_water_cm"], math.exp(-sw * r["sample_water_cm"]),
             contrast(sw, r["sample_water_cm"])],
            ["aluminium", r["sample_al_cm"], math.exp(-sal * r["sample_al_cm"]),
             contrast(sal, r["sample_al_cm"])],
            ["water 0.05 cm", 0.05, math.exp(-sw * 0.05), contrast(sw, 0.05)],
            ["Cd 0.01 cm", 0.01, math.exp(-scd * 0.01), contrast(scd, 0.01)],
            ["Al 0.05 cm", 0.05, math.exp(-sal * 0.05), contrast(sal, 0.05)]]
    rep.table(["object", "t cm", "transmission", "contrast"], rows,
              ["s", ".3f", ".5f", ".5f"])
    rep.line()
    t_w = r["sample_water_cm"]
    rep.line(f"{t_w:g} cm water inside {r['sample_al_cm']:g} cm aluminium:")
    i_al = math.exp(-sal * r["sample_al_cm"])
    i_in = math.exp(-sal * (r["sample_al_cm"] - t_w) - sw * t_w)
    rep.kv("signal behind Al only", i_al, ".5f")
    rep.kv("signal behind Al with water layer", i_in, ".5f")
    rep.kv("contrast of the water layer (base: Al only)", 1 - i_in / i_al, ".5f")
    rep.kv("attenuation length ratio, Al / water",
           (1 / sal) / (1 / sw), ".2f")
    # counting statistics at one detector pixel (Poisson), threshold from the register
    from scipy.optimize import brentq
    pix = (r["detector_blur_um"] * 1e-4) ** 2          # cm2, pixel = blur size
    n0 = r["fluence_for_image_n_per_cm2"] * pix         # incident neutrons per pixel
    n_a, n_b = n0 * i_al, n0 * i_in
    rep.line()
    rep.kv("incident neutrons per pixel (fluence x pixel area)", n0, ".1f")
    rep.kv("counts behind Al only / behind Al + water", n_a, ".1f")
    rep.kv("  with water layer", n_b, ".1f")
    cnr = (n_a - n_b) / math.sqrt(n_a + n_b)
    rep.kv("signal-to-noise of the water layer, (Na - Nb)/sqrt(Na + Nb)", cnr, ".2f")

    def cnr_of(t):
        ib = math.exp(-sal * (r["sample_al_cm"] - t) - sw * t)
        return n0 * (i_al - ib) / math.sqrt(n0 * (i_al + ib)) - r["cnr_threshold"]
    t_min = brentq(cnr_of, 1e-6, r["sample_al_cm"])
    rep.kv("threshold used (illustrative)", r["cnr_threshold"], ".1f")
    rep.kv("thinnest water layer detected at that threshold (cm)", t_min, ".4f")
    rep.save("companion/ch31/expected/l_e_image.txt")


def flux():
    r = c.reg("radiography")
    pos = c.position(r["position"])
    rep = Report()
    rep.line(f"inlet flux phi_th = {pos['phi_th']:.3e} (graphite_row, Ch 26)")
    rows = []
    for ld in r["ld"]:
        f_img = pos["phi_th"] * m.inlet_to_image(ld)
        ug = m.unsharpness(r["gap_cm"], ld)
        tot = math.sqrt(ug ** 2 + (r["detector_blur_um"] * 1e-4) ** 2)
        rows.append([ld, m.inlet_to_image(ld), f_img, ug * 10, tot * 10,
                     r["fluence_for_image_n_per_cm2"] / f_img])
    rep.table(["L/D", "phi_img/phi_0", "phi_img", "U_g mm", "blur mm",
               "t_exp s"], rows, [".0f", ".3e", ".3e", ".3f", ".3f", ".4f"])
    rep.line("U_g = gap/(L/D), gap = " + f"{r['gap_cm']:g} cm; blur = sqrt(U_g^2 + b^2)")
    rep.line()
    ld_eq = r["gap_cm"] / (r["detector_blur_um"] * 1e-4)
    rep.kv("L/D at which U_g equals the detector blur", ld_eq, ".1f")
    rep.kv("flux at that L/D", pos["phi_th"] * m.inlet_to_image(ld_eq), ".4e")
    rep.kv("flux ratio L/D 100 -> 200 (expected 4)", m.inlet_to_image(100) / m.inlet_to_image(200), ".3f")
    rep.save("companion/ch31/expected/l_e_flux.txt")


def tube():
    r = c.reg("beam")
    rd = c.reg("radiography")
    pos = c.position(r["position"])
    bi = data.nuclear()["beam_materials"]["Bi"]
    rho = bi["density_g_cm3"]["value"]
    mw = c.aw("Bi")
    n_bi = rho * data.constant("NA_per_mol") / mw
    sa = n_bi * bi["sigma_a_b"]["value"] * m.BARN
    ss = n_bi * bi["sigma_s_b"]["value"] * m.BARN
    rep = Report()
    rows = []
    for d in r["aperture_cm"]:
        ld = r["tube_length_cm"] / d
        area = math.pi * d ** 2 / 4
        rows.append([d, ld, area, pos["phi_th"] * m.inlet_to_image(ld)])
    rep.table(["D cm", "L/D", "aperture cm2", "phi_img"],
              rows, [".1f", ".1f", ".2f", ".3e"])
    rep.line(f"tube length L = {r['tube_length_cm']:g} cm; image-plane flux "
             "= phi_0/(16 (L/D)^2)")
    rep.line()
    rep.kv("Bi atoms per cm3", n_bi, ".4e")
    rep.kv("Sigma_a Bi (1/cm)", sa, ".4e")
    rep.kv("Sigma_s Bi (1/cm), all scattering (polycrystal bound)", ss, ".4f")
    t = r["filter_bi_cm"]
    t_best = math.exp(-sa * t)
    t_worst = math.exp(-(sa + ss) * t)
    rep.kv("thermal-neutron transmission, absorption only (best)", t_best, ".4f")
    rep.kv("thermal-neutron transmission, all scattering (worst)", t_worst, ".4f")
    rows = []
    for e, mr in zip(bi["mu_rho_cm2_g"]["energies_MeV"], bi["mu_rho_cm2_g"]["values"]):
        mu = mr * rho
        rows.append([e, mr, mu, math.exp(-mu * t), math.exp(-mu * t) / t_best])
    rep.table(["E MeV", "mu/rho", "mu /cm", "gamma trans", "gamma/n (best)"], rows,
              [".1f", ".5f", ".4f", ".3e", ".3e"])
    rep.line(f"filter thickness {t:g} cm; narrow beam, no build-up (optimistic)")
    r0 = r["gamma_to_thermal_ratio_inlet"]
    rep.kv("gamma per thermal neutron at the inlet (teaching)", r0, ".2f")
    rep.kv("after the filter at 1 MeV, best case", r0 * rows[0][4], ".3e")
    rep.kv("worst case: gamma per thermal neutron after filter at 1 MeV",
           r0 * math.exp(-bi["mu_rho_cm2_g"]["values"][0] * rho * t) / t_worst, ".3e")
    rep.kv("improvement of gamma/n at 1 MeV, best case (T_n / T_g)",
           t_best / math.exp(-bi["mu_rho_cm2_g"]["values"][0] * rho * t), ".1f")
    rep.kv("improvement of gamma/n at 1 MeV, worst case", t_worst / math.exp(
        -bi["mu_rho_cm2_g"]["values"][0] * rho * t), ".1f")
    rep.kv("exposure-time factor 1/T_n, best / worst", 1 / t_best, ".4f")
    rep.kv("  worst", 1 / t_worst, ".2f")
    tgt = r["gamma_to_thermal_target"]
    mu1 = bi["mu_rho_cm2_g"]["values"][0] * rho
    for lab, sn in (("best", sa), ("worst", sa + ss)):
        tt = math.log(r0 / tgt) / (mu1 - sn)
        rep.kv(f"thickness for gamma/n = {tgt:g} at 1 MeV, {lab} case (cm)", tt, ".2f")
        rep.kv(f"  neutron transmission at that thickness, {lab}", math.exp(-sn * tt), ".4f")
    nu = data.nuclear()["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]["value"]
    src = data.reg("hrr.power") * 1e6 * data.reg("hrr.fissions_per_joule") * nu
    rep.line()
    rep.kv("neutron production of the core, power x fissions/J x nu (n/s)", src, ".3e")
    for d in r["aperture_cm"]:
        out = pos["phi_th"] / 4.0 * math.pi * d * d / 4.0
        rep.kv(f"one-way thermal current out of an aperture D = {d:g} cm (n/s)", out, ".3e")
        rep.kv(f"  as a fraction of core neutron production", out / src, ".2e")
    rep.kv("thermal neutron wavelength (nm), E = 0.0253 eV", m6.wavelength_nm(0.0253), ".4f")
    rep.save("companion/ch31/expected/l_f_tube.txt")


def main():
    image()
    flux()
    tube()


if __name__ == "__main__":
    main()
