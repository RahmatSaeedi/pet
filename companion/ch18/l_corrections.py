"""Lesson sec-ch18-e-corrections: target and product burnup, thermal
self-shielding of a foil, resonance self-shielding (order of magnitude),
gamma self-absorption, live time and a variable power history
(eq-ch18-burn, eq-ch18-gth, eq-ch18-selfabs, eq-ch18-history).

    python companion/ch18/l_corrections.py
"""
import math

import numpy as np

from common import NA, Report, data, lam, model, molar, mu_rho, position, save, sigma0, t18
from homayoun.chapters import load

T_POOL_K = 311.15   # 38 C pool water, the temperature Chapter 26 (l_resonance) broadens at


def doppler_peak() -> tuple[float, float]:
    """Capture and total cross section of Au-197 at the top of the 4.9 eV
    resonance, Doppler-broadened at the pool temperature (Chapter 6 psi-chi
    routine, ENDF/B-VIII.0 parameters)."""
    m6, i6 = load(6, "model"), load(6, "inputs")
    r = i6.resonances("Au-197")
    e = np.linspace(4.80, 5.00, 2001)
    cap, tot = m6.doppler_capture_total(e, r["rows"], r["awr"], r["spin"], T_POOL_K,
                                        r["radius_fm"])
    k = int(np.argmax(cap))
    return float(cap[k]), float(tot[k])


def foil_taus() -> tuple[float, float, float]:
    """Optical thickness of pure gold 25 um at the broadened 4.9 eV peak and
    at 2200 m/s, and of the alloy foil at the broadened peak."""
    g = t18("gold_foils")
    rho_au = float(data.reg("materials06.density_Au"))
    rho_al = float(data.reg("materials06.density_Al"))
    n_au = rho_au / molar("Au") * NA
    n_alloy = g["alloy_au_mass_fraction"] * rho_al / molar("Au") * NA
    tot = doppler_peak()[1]
    return (n_au * tot * 1e-24 * 0.0025, n_au * sigma0("Au-197") * 1e-24 * 0.0025,
            n_alloy * tot * 1e-24 * g["foil_thickness_cm"])


def alloy_resonance_g(n_au: float, t_cm: float, sa_al: float, n_al: float) -> float:
    """Epithermal self-shielding of the dilute Al-Au foil: ratio of shielded to
    thin capture over 0.5 eV - 10 keV in an isotropic 1/E flux, slab, with the
    aluminium as background absorber and scatterer (Chapter 26 lump model)."""
    m6, i6, m26 = load(6, "model"), load(6, "inputs"), load(26, "model")
    r = i6.resonances("Au-197")
    e = m6.log_grid(1.0e-3, 1.0e4, r["rows"], n_dec=200, n_res=300)
    cap, tot = m6.doppler_capture_total(e, r["rows"], r["awr"], r["spin"], T_POOL_K,
                                        r["radius_fm"])
    ss_al = n_al * float(data.nuclear()["neutron_xs"]["nuclides"]["Al-27"]["sigma_s_bound"]["value"]) * 1e-24
    thin, shd = m26.lump_rate_factor(e, 1.0 / e, cap, tot, n_au, "slab", t_cm, 0.5, 1.0e4,
                                     sa_al, ss_al)
    return shd / thin


def main() -> None:
    rep = Report()
    m6 = load(6, "model")
    g = t18("gold_foils")
    rho_au = float(data.reg("materials06.density_Au"))
    rho_al = float(data.reg("materials06.density_Al"))
    # 1. target burnup: gold foil (negligible) and Lu-176 one day in the trap
    rep.line("1. Target burnup during irradiation (exact / thin-target formula)")
    phi_th, f = position("in-core")
    import foil_record
    r_au = foil_record.build().bare.r_true
    # Chapter 6, WE 6-3 output: Lu-176 rate per nucleus in the flux trap
    import os
    with open(os.path.join(data.ROOT, "companion", "ch06", "expected", "we3_hogdahl.txt"),
              encoding="utf-8") as fh:
        line = [x for x in fh if x.startswith("flux trap") and "Lu-176" in x][0]
    # Chapter 6 prints the rate at the rounded teaching flux of A-100; the
    # rate is proportional to phi_th at fixed f, so scale it to Chapter 10's
    # unrounded trap mean (the value the studio and Chapter 17 use)
    phi_trap = load(10, "handover").load()["anl.bol.phi_th.trap_vol_avg.axial_avg"]
    r_lu = float(line.split()[6]) * phi_trap / position("flux trap")[0]
    rows = []
    for name, r, t_irr, lmb in (("Au foil 10 min in-core", r_au, 600.0, lam("Au-198")),
                                ("Au foil 1 d in-core", r_au, 86400.0, lam("Au-198")),
                                ("Lu-176 1 d, trap rate", r_lu, 86400.0, lam("Lu-177")),
                                ("Lu-176 7 d, trap rate", r_lu, 7 * 86400.0, lam("Lu-177"))):
        fac = model.burnup_factor(r / 1e-24, 1.0, t_irr, lmb)
        rows.append([name, r * t_irr, fac])
    rep.table(["case", "r t_irr", "A_true/A_thin"], rows, ["s", ".3e", ".5f"])
    rep.line(f"(Lu-176 rate per nucleus in the trap {r_lu:.4g} 1/s: Chapter 6 WE 6-3,")
    rep.line(f" scaled to Chapter 10's trap mean phi_th {phi_trap:.4e})")
    rep.line("(rows above: target burnup only, product capture left out)")
    rep.line()
    # 1a. Lu-177 also captures (the same datum Chapter 17 reads, U-240)
    s177 = float(data.nuclear()["activation_ch25"]["sigma_lu177"]["value"])
    rep.line("1a. Lu-176 with capture in Lu-177 (activation_ch25.sigma_lu177, as Chapter 17)")
    rep.kv("sigma of Lu-177 (tag c, U-240)", s177, ".0f", "b")
    rep.kv("trap phi_th (Chapter 10 hand-over)", phi_trap, ".4e", "1/(cm2 s)")
    rows = []
    for days in (1, 7):
        t_irr = days * 86400.0
        exact = model.burnup_factor(r_lu / 1e-24, 1.0, t_irr, lam("Lu-177"),
                                    sigma_p_b=s177 * phi_trap)
        approx = 1.0 - r_lu * t_irr / 2 - s177 * 1e-24 * phi_trap * t_irr / 2
        rows.append([f"Lu {days} d, both", r_lu * t_irr,
                     s177 * 1e-24 * phi_trap * t_irr, exact, approx])
    rep.table(["case", "r t", "s_p phi t", "A_true/A_thin", "1-rt/2-spt/2"],
              rows, ["s", ".4f", ".4f", ".5f", ".5f"])
    rep.line()
    # 1b. product burnup of Au-198 by its own capture (Bell et al. 1955)
    sp = float(data.nuclear()["neutron_xs"]["nuclides"]["Au-198"]["sigma_g"]["value"])
    lp = lam("Au-198") + sp * 1e-24 * phi_th
    rep.line("1b. Gold with product burnup (Au-198 capture, in-core phi_th)")
    rep.kv("sigma_g of Au-198", sp, ".0f", "b")
    rep.kv("sigma_p phi_th", sp * 1e-24 * phi_th, ".4e", "1/s")
    rep.kv("lambda' = lambda + sigma_p phi", lp, ".4e", "1/s")
    rep.kv("sigma_p phi / lambda", sp * 1e-24 * phi_th / lam("Au-198"), ".4f")
    for name, t_irr in (("Au 10 min, target + product", 600.0),
                        ("Au 1 d, target + product", 86400.0)):
        rep.kv(name, model.burnup_factor(r_au / 1e-24, 1.0, t_irr, lam("Au-198"),
                                         sigma_p_b=sp * 1e-24 * phi_th / 1e-24), ".5f")
    rep.line()
    # 2. thermal self-shielding of a pure gold foil and of the alloy
    rep.line("2. Thermal self-shielding G_th = (1 - 2 E3(tau)) / (2 tau)")
    n_au = rho_au / molar("Au") * NA
    sa_au = n_au * sigma0("Au-197") * 1e-24
    n_al = rho_al / float(data.nuclear()["atomic_weight"]["Al"]["value"]) * NA
    sa_al = n_al * float(data.nuclear()["neutron_xs"]["nuclides"]["Al-27"]["sigma_a"]["value"]) * 1e-24
    sa_alloy = sa_al + g["alloy_au_mass_fraction"] * rho_al / molar("Au") * NA * sigma0("Au-197") * 1e-24
    rows = []
    for name, sa, t in (("pure Au 25 um", sa_au, 0.0025), ("pure Au 50 um", sa_au, 0.0050),
                        ("pure Au 100 um", sa_au, 0.0100),
                        ("Al-0.1% Au 100 um", sa_alloy, g["foil_thickness_cm"])):
        tau = sa * t
        rows.append([name, sa, tau, model.g_thermal_slab(tau)])
    rep.table(["foil", "Sigma_a 1/cm", "tau", "G_th"], rows, ["s", ".4f", ".4e", ".5f"])
    tau25 = sa_au * 0.0025
    rep.kv("thin-foil form 1 - (tau/2)(3/2 - gamma - ln tau), 25 um",
           1 - tau25 / 2 * (1.5 - 0.5772156649 - math.log(tau25)), ".5f")
    rep.kv("alloy: G_th with gold alone (no aluminium)",
           model.g_thermal_slab((sa_alloy - sa_al) * g["foil_thickness_cm"]), ".6f")
    rep.line()
    # 3. the 4.9 eV resonance of Au-197: peak cross section and optical depth
    res = data.nuclear()["neutron_xs"]["resonances"]["Au-197"]
    e0, j, gn, gg = res["rows"][2]
    gj = m6.spin_factor(j, res["spin"])
    s_pk = m6.peak_sigma0(e0, gn, gn + gg, gj, res["AWR"])
    rep.line("3. Au-197 resonance at %.4f eV (ENDF/B-VIII.0 parameters)" % e0)
    rep.kv("peak total cross section, nuclei at rest", s_pk, ".4g", "b")
    rep.kv("pure Au 25 um: tau at that peak", n_au * s_pk * 1e-24 * 0.0025, ".3f")
    cap_d, tot_d = doppler_peak()
    rep.kv(f"peak capture, Doppler at {T_POOL_K} K", cap_d, ".4g", "b")
    rep.kv(f"peak total, Doppler at {T_POOL_K} K", tot_d, ".4g", "b")
    rep.kv("pure Au 25 um: tau at the broadened peak", n_au * tot_d * 1e-24 * 0.0025, ".3f")
    rep.kv("  fraction passing straight through", math.exp(-n_au * tot_d * 1e-24 * 0.0025), ".4f")
    rep.kv("  fraction left at half depth", math.exp(-n_au * tot_d * 1e-24 * 0.00125), ".4f")
    n_alloy = g["alloy_au_mass_fraction"] * rho_al / molar("Au") * NA
    rep.kv("alloy 0.1 % Au 100 um: tau at the broadened peak",
           n_alloy * tot_d * 1e-24 * g["foil_thickness_cm"], ".4f")
    g_res = alloy_resonance_g(n_alloy, g["foil_thickness_cm"], sa_al, n_al)
    rep.kv("alloy: resonance self-shielding G_epi (1/E, 0.5 eV - 10 keV)", g_res, ".5f")
    rep.kv("  loss of epithermal activation", 100 * (1 - g_res), ".2f", "%")
    rep.line()
    # 4. gamma self-absorption at 411.8 keV
    rep.line("4. Gamma self-absorption, slab: (1 - exp(-mu t)) / (mu t)")
    mu_au = mu_rho("Au", 0.4118) * rho_au
    mu_al = mu_rho("Al", 0.4118) * rho_al
    rep.kv("mu/rho Au at 411.8 keV (log-log)", mu_rho("Au", 0.4118), ".4f", "cm2/g")
    rep.kv("mu/rho Al at 411.8 keV (log-log)", mu_rho("Al", 0.4118), ".4f", "cm2/g")
    for name, mu, t in (("pure Au 25 um", mu_au, 0.0025), ("pure Au 100 um", mu_au, 0.0100),
                        ("Al alloy 100 um", mu_al, g["foil_thickness_cm"])):
        rep.kv(f"{name}: escape factor", model.gamma_self_absorption(mu * t), ".5f")
    rep.line()
    # 5. a variable power history during a 600 s irradiation
    rep.line("5. Power history: 300 s at 5 MW then 300 s at 10 MW (Au-198)")
    lm = lam("Au-198")
    h = model.history_factor([5.0, 10.0], [300.0, 300.0], lm)
    fs = 1 - math.exp(-lm * 600.0)
    rep.kv("sum of interval factors / P_last", h, ".5e")
    rep.kv("constant-power F_s (600 s)", fs, ".5e")
    rep.kv("ratio (history / constant)", h / fs, ".5f")
    rep.kv("time-averaged power / final power", 0.75, ".5f")
    lm_mn = lam("Mn-56")
    h2 = model.history_factor([5.0, 10.0], [3600.0, 3600.0], lm_mn)
    fs2 = 1 - math.exp(-lm_mn * 7200.0)
    rep.kv("Mn-56, 1 h at 5 then 1 h at 10 MW: ratio", h2 / fs2, ".5f")
    save(rep, "l_corrections")


if __name__ == "__main__":
    main()
