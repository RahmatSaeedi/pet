"""Chapter 8 (v4) lesson programs: the hand calculations of the lessons,
checked one by one. Each function writes companion/ch08/expected/lesson_*.txt.

    python companion/ch08/lessons.py

Every input comes from data/*.yml through common.py (ENDF/B-VIII.0 group
tables of this chapter, Ch 6 neutron data, Ch 7 Lamarsh tables, the HRR
register and the slowing08 teaching values A-140 ... A-153).
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq

from common import (model, data, moderator, xs_func, mixture, dilution_u238,
                    u238_resonances, nu_bar, nxv, MASS_NUMBER, MASS_RATIO)
from homayoun.chapters import load
from homayoun.report import Report

OUT = "companion/ch08/expected/"
NUCS = [("H-1", 1), ("H-2", 2), ("Be-9", 9), ("C-12", 12), ("O-16", 16),
        ("Al-27", 27), ("U-238", 238)]
NUCS = [(n, MASS_RATIO[n]) for n, _ in NUCS]


def collision():
    """Lesson b-collision: one elastic collision at 2 MeV."""
    r = Report()
    r.line("One elastic collision of a 2 MeV neutron, isotropic in the CM frame")
    rows = []
    for name, A in NUCS:
        a = model.alpha(A)
        rows.append([name, A, a, 2.0 * a, 2.0 * model.mean_energy_ratio(A),
                     (1.0 - a) / 2.0])
    r.table(["nuclide", "A", "alpha", "E'min MeV", "<E'> MeV", "<dE>/E"],
            rows, ["", ".4f", ".4f", ".4f", ".4f", ".4f"])
    rng = np.random.default_rng(int(data.reg("slowing08.mc_seed")))
    mc = model.mc_collision(MASS_RATIO["C-12"], 200000, rng)
    r.line()
    r.line("Monte Carlo check for C-12 (200000 collisions, uniform CM cosine)")
    r.kv("mean E'/E, MC", mc["mean_ratio"], ".4f")
    r.kv("mean E'/E, (1+alpha)/2", model.mean_energy_ratio(MASS_RATIO["C-12"]), ".4f")
    r.kv("mean ln(E/E'), MC", mc["mean_log"], ".4f")
    r.kv("xi(12), closed form", model.xi(MASS_RATIO["C-12"]), ".4f")
    r.kv("shares in 4 equal parts of E'", "  ".join(f"{s:.4f}" for s in mc["shares"]))
    r.save(OUT + "lesson_collision.txt")


def lethargy():
    """Lesson b-lethargy: xi by quadrature, and why the mean of ln E matters."""
    r = Report()
    r.line("xi = <ln(E/E')> by the trapezoidal rule (200 intervals) and closed form")
    rows = []
    for name, A in NUCS[1:]:
        a = model.alpha(A)
        x = np.linspace(a, 1.0, 201)                  # x = E'/E
        f = np.log(1.0 / x) / (1.0 - a)
        rows.append([name, float(np.trapezoid(f, x)), model.xi(A),
                     model.collisions(2e6, 1.0, model.xi(A)),
                     model.collisions(2e6, 0.0253, model.xi(A))])
    r.table(["nuclide", "xi numeric", "xi exact", "n 2MeV>1eV", "n >0.0253"],
            rows, ["", ".5f", ".5f", ".1f", ".1f"])
    rng = np.random.default_rng(int(data.reg("slowing08.mc_seed")) + 1)
    n = 18
    mc = model.mc_hydrogen_chain(n, 200000, rng)
    r.line()
    r.line(f"{n} collisions on hydrogen from 2 MeV (200000 neutrons)")
    r.kv("mean energy, MC", 2e6 * mc["mean_E"], ".3g", "eV")
    r.kv("mean energy, 2 MeV/2^18", 2e6 / 2 ** n, ".3g", "eV")
    r.kv("exp(<ln E>), MC", 2e6 * mc["geo_E"], ".3g", "eV")
    r.kv("2 MeV exp(-18 xi)", 2e6 * math.exp(-n), ".3g", "eV")
    r.kv("median energy, MC", 2e6 * mc["median_E"], ".3g", "eV")
    r.save(OUT + "lesson_xi.txt")


def mixtures():
    """Lesson b-mixtures: xi-bar and slowing-down power of the moderators at 1 eV."""
    r = Report()
    r.line("Moderators at 1 eV (ENDF/B-VIII.0 elastic, Lamarsh densities)")
    rows = []
    for mod in ("H2O", "D2O", "Be", "graphite"):
        comp = moderator(mod)["nuclides"]
        parts = [(N * model.BARN * float(xs_func(n)(1.0)), model.xi(MASS_RATIO[n]))
                 for n, N in comp]
        Ss = sum(s for s, _ in parts)
        xs = sum(s * x for s, x in parts)
        rows.append([mod, moderator(mod)["N_molecule"], Ss, xs / Ss, xs, 1.0 / Ss])
    r.table(["moderator", "N mol 1/cm3", "Sigma_s", "xi-bar", "xiSigma_s", "l_s cm"],
            rows, ["", ".4e", ".4f", ".4f", ".4f", ".3f"])
    r.line()
    r.line("microscopic elastic cross sections at 1 eV (b)")
    r.line("  ".join(f"{n} {float(xs_func(n)(1.0)):.3f}"
                     for n in ("H-1", "H-2", "Be-9", "C-12", "O-16")))
    r.line("the same, average over 2 to 2.5 MeV (b)")
    r.line("  ".join(f"{n} {float(xs_func(n)(2.25e6)):.3f}"
                     for n in ("H-1", "H-2", "Be-9", "C-12", "O-16")))
    # thermal diffusion time of water: v Sigma_a is speed-independent (1/v)
    Nw = moderator("H2O")["N_molecule"]
    sa0 = Nw * model.BARN * (2 * nxv("H-1", "sigma_g") + nxv("O-16", "sigma_g"))
    v0 = 2.2e5
    sa_bar = float(data.nuclear()["diffusion_data"]["moderators_20C"]["H2O"]["sigma_a_cm"])
    vbar = 2.0 / math.sqrt(math.pi) * v0
    r.line()
    r.line("water, thermal diffusion time t_d = 1/(v Sigma_a(v)), 1/v absorber")
    r.kv("Sigma_a at 2200 m/s (Ch 6 data)", sa0, ".5f", "1/cm")
    r.kv("t_d = 1/(v0 Sigma_a(v0))", 1e6 / (v0 * sa0), ".1f", "us")
    r.kv("Lamarsh Maxwellian-averaged Sigma_a", sa_bar, ".4f", "1/cm")
    r.kv("Maxwellian mean speed (2/sqrt pi) v0", vbar / 100, ".0f", "m/s")
    r.kv("t_d = 1/(v_bar Sigma_a_bar)", 1e6 / (vbar * sa_bar), ".1f", "us")
    r.kv("wrong pairing 1/(v0 Sigma_a_bar)", 1e6 / (v0 * sa_bar), ".1f", "us")
    # heavy water with a weight fraction w of light water (per-gram mixing)
    md = moderator("D2O")
    Nd = md["N_molecule"]
    sad = Nd * model.BARN * (2 * nxv("H-2", "sigma_g") + nxv("O-16", "sigma_g"))
    xsd = sum(N * model.BARN * float(xs_func(n)(1.0)) * model.xi(MASS_RATIO[n])
              for n, N in md["nuclides"])
    rho_w = moderator("H2O")["rho"]
    r.line()
    r.line("heavy water with a weight fraction w of light water")
    r.line("(Sigma_a Maxwellian-averaged, x sqrt(pi)/2, as in the MR table)")
    rows = []
    for w in (0.0, 0.0025, 0.01):
        sa = md["rho"] * ((1 - w) * sad / md["rho"] + w * sa0 / rho_w)             * math.sqrt(math.pi) / 2
        rows.append([w, sa, sa / (sad * math.sqrt(math.pi) / 2), xsd / sa])
    r.table(["w", "Sigma_a 1/cm", "x pure", "MR"], rows,
            [".4f", ".3e", ".2f", ".0f"])
    r.save(OUT + "lesson_mixtures.txt")


def density():
    """Lesson c-density: q from the asymptotic flux equals the source."""
    r = Report()
    r.line("q(E) from phi = S/(xi Sigma_s E) by numerical integration (S = 1)")
    rows = []
    for name, A in NUCS[1:]:
        Ss = 0.5
        x = model.xi(A)
        q = model.q_from_flux(A, 100.0, lambda E: 1.0 / (x * Ss * E),
                              lambda E: np.full_like(E, Ss))
        rows.append([name, A, x, q])
    r.table(["nuclide", "A", "xi", "q / S"], rows, ["", ".4f", ".4f", ".5f"])
    r.save(OUT + "lesson_density.txt")


def hydrogen_const():
    """Lesson c-hydrogen: constant Sigma_a/Sigma_s = 0.05, exact vs numeric."""
    E0, E1, ratio = 1.0e4, 1.0, 0.05
    u = model.make_mesh(E0, E1, [(E1, 1.0e-3)])
    n = len(u) - 1
    src = np.zeros(n)
    src[0] = 1.0
    phi, q, _ = model.slowing_down(u, [(1.0, np.full(n, 1.0))], np.full(n, ratio), src)
    c = 1.0 / (1.0 + ratio)
    U = math.log(E0 / E1)
    r = Report()
    r.line(f"pure hydrogen, Sigma_a/Sigma_s = {ratio}, source at {E0:g} eV")
    r.kv("c = Sigma_s/Sigma_t", c, ".6f")
    r.kv("Sigma_a/Sigma_t", 1.0 - c, ".6f")
    r.kv("lethargy to 1 eV", U, ".4f")
    r.kv("exact q(1 eV)/S = c exp(-(1-c)u)", c * math.exp(-(1.0 - c) * U), ".5f")
    r.kv("numeric solver", float(q[-1]), ".5f")
    r.kv("weak absorption exp(-r u)", math.exp(-ratio * U), ".5f")
    r.save(OUT + "lesson_hydrogen.txt")


def asymptotic():
    """Lesson c-asymptotic: size of the slowing-down flux in the HRR core."""
    P = float(data.reg("hrr.power")) * 1e6                    # W
    fpj = float(data.reg("hrr.fissions_per_joule"))
    R = float(data.reg("hrr.fuel_trap_radius_cm"))
    H = float(data.reg("hrr.active_height")) / 10.0
    V = math.pi * R * R * H
    nu = nu_bar()
    F = P * fpj / V
    S = nu * F
    mix = mixture()
    xiSs = sum(N * model.BARN * float(xs_func(n)(1.0)) * model.xi(MASS_RATIO[n])
               for n, N in (("H-1", mix["H-1"]), ("O-16", mix["O-16"])))
    xiSs += mix["Al-27"] * model.BARN * nxv("Al-27", "sigma_s_free") * model.xi(MASS_RATIO["Al-27"])
    flux = data.reg("hrr_anl.flux_leu_bol")
    E1 = 5531.0
    E2 = float(data.reg("hrr_xs2g.group_boundary_eV"))
    per_u = flux[1] / math.log(E1 / E2)
    r = Report()
    r.kv("HRR power", P / 1e6, ".0f", "MW")
    r.kv("equivalent core volume pi R^2 H", V, ".4e", "cm3")
    r.kv("fission rate density", F, ".4e", "1/(cm3 s)")
    r.kv("nu-bar (U-235, thermal)", nu, ".4f")
    r.kv("source density S = nu F", S, ".4e", "1/(cm3 s)")
    r.kv("xi Sigma_s of the mixture (1 eV)", xiSs, ".4f", "1/cm")
    r.kv("E phi(E) = S/(xi Sigma_s), no leakage", S / xiSs, ".4e", "1/(cm2 s)")
    r.kv("ANL phi_2 (0.625 eV - 5.531 keV)", flux[1], ".4e", "1/(cm2 s)")
    r.kv("lethargy width of that group", math.log(E1 / E2), ".4f")
    r.kv("ANL phi_2 per unit lethargy", per_u, ".4e", "1/(cm2 s)")
    r.kv("ratio ANL / infinite medium", per_u / (S / xiSs), ".3f")
    r.save(OUT + "lesson_asymptotic.txt")


def weakabs():
    """Lesson c-weakabs: carbon with a 1/v absorber, numeric vs Fermi's formula."""
    E0, E1 = 1.0e4, 1.0
    Ss = 0.4
    u = model.make_mesh(E0, E1, [(E1, 2.0e-3)])
    mid = 0.5 * (u[:-1] + u[1:])
    E = E0 * np.exp(-mid)
    x = model.xi(MASS_RATIO["C-12"])
    rows = []
    for ratio in (0.001, 0.01, 0.05, 0.2):
        Sa = ratio * Ss / np.sqrt(E)
        src = np.zeros(len(E))
        src[0] = 1.0
        phi, q, _ = model.slowing_down(u, [(MASS_RATIO["C-12"], np.full(len(E), Ss))], Sa, src)
        # numeric escape from the end of the source bin to 1 eV
        num = float(q[-1] / (1.0 - Sa[0] * phi[0] * (u[1] - u[0])))
        fermi_t = math.exp(-float(np.trapezoid(Sa / (x * (Ss + Sa)), mid)))
        fermi_s = math.exp(-float(np.trapezoid(Sa / (x * Ss), mid)))
        rows.append([ratio, num, fermi_t, fermi_s])
    r = Report()
    r.line("Carbon (graphite), constant Sigma_s, Sigma_a = r Sigma_s / sqrt(E/1 eV)")
    r.line(f"escape probability from {E0:g} eV to {E1:g} eV")
    r.table(["r at 1 eV", "numeric", "Fermi (St)", "Fermi (Ss)"], rows,
            [".3f", ".5f", ".5f", ".5f"])
    r.save(OUT + "lesson_weakabs.txt")


def kernel():
    """Lesson d-kernel: moments of the Gaussian point kernel."""
    tau = float(data.nuclear()["diffusion_data"]["fast_group"]["H2O"]["tau_cm2"])
    rr = np.linspace(0.0, 120.0, 120001)
    G = np.exp(-rr ** 2 / (4 * tau)) / (4 * math.pi * tau) ** 1.5
    shell = 4 * math.pi * rr ** 2 * G
    norm = float(np.trapezoid(shell, rr))
    r2 = float(np.trapezoid(shell * rr ** 2, rr)) / norm
    rms = math.sqrt(r2)
    inside = float(np.trapezoid(shell[rr <= rms], rr[rr <= rms])) / norm
    out2 = 1.0 - float(np.trapezoid(shell[rr <= 2 * rms], rr[rr <= 2 * rms])) / norm
    r = Report()
    r.kv("tau of water (Lamarsh Table 5.3)", tau, ".1f", "cm2")
    r.kv("integral of 4 pi r^2 G dr", norm, ".6f")
    r.kv("<r^2> numeric", r2, ".3f", "cm2")
    r.kv("6 tau", 6 * tau, ".3f", "cm2")
    r.kv("rms distance sqrt(6 tau)", rms, ".3f", "cm")
    r.kv("share with r < rms", inside, ".4f")
    r.kv("share with r > 2 rms", out2, ".4f")
    r.kv("most probable r = sqrt(4 tau)", math.sqrt(4 * tau), ".3f", "cm")
    r.save(OUT + "lesson_kernel.txt")


def agevalues():
    """Lesson d-values: constant-cross-section age of water and graphite by hand."""
    r = Report()
    lnr = math.log(2.0e6 / float(data.reg("slowing08.thermal_cutoff_eV")))
    r.kv("ln(2 MeV / 0.625 eV)", lnr, ".4f")
    ext = math.log(float(data.reg("slowing08.thermal_cutoff_eV")) / 0.0253)
    r.kv("ln(0.625 eV / 0.0253 eV)", ext, ".4f")
    rows = []
    for mod in ("H2O", "D2O", "Be", "graphite"):
        comp = moderator(mod)["nuclides"]
        Ss = tr = xs = 0.0
        for n, N in comp:
            s = N * model.BARN * float(xs_func(n)(1.0))
            A = MASS_RATIO[n]
            Ss += s
            tr += s * (1.0 - model.mu0_lab(A))
            xs += s * model.xi(A)
        rows.append([mod, Ss, tr, xs, 1.0 / (3.0 * tr), lnr / (3.0 * tr * xs),
                     ext / (3.0 * tr * xs)])
    r.table(["moderator", "Sigma_s", "Sigma_tr", "xiSigma_s", "D cm", "tau cm2",
             "+tau to 0.0253"], rows, ["", ".4f", ".4f", ".4f", ".4f", ".1f", ".1f"])
    comp = moderator("H2O")["nuclides"]
    S2 = sum(N * model.BARN * float(xs_func(n)(2.25e6)) for n, N in comp)
    r.line()
    r.line("water: the first flight of a 2.25 MeV neutron (average over 2-2.5 MeV)")
    r.kv("Sigma_s at 2.25 MeV", S2, ".4f", "1/cm")
    r.kv("mean free path l = 1/Sigma_s", 1.0 / S2, ".3f", "cm")
    r.kv("<d^2> = 2 l^2 of the first flight", 2.0 / S2 ** 2, ".2f", "cm2")
    r.kv("its share of the age, 2 l^2/6", 2.0 / S2 ** 2 / 6.0, ".2f", "cm2")
    # a single 2 MeV source versus the fission-spectrum average (energy-dependent data)
    from common import age_table, age_from, mean_age
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    r.line()
    r.line("energy-dependent data: age to 0.625 eV from a 2 MeV source and")
    r.line("averaged over the fission spectrum")
    rows = []
    for mod in ("H2O", "graphite"):
        comp = moderator(mod)["nuclides"]
        tab = age_table(comp)
        rows.append([mod, age_from(*tab, 2.0e6, Ec), mean_age(comp, Ec, table=tab)])
    r.table(["moderator", "tau 2 MeV", "tau spectrum"], rows, ["", ".1f", ".1f"])
    r.save(OUT + "lesson_agevalues.txt")


def albedo():
    """Lesson e-reflector: Chapter 7's thermal albedo (physical thickness,
    extrapolated back face) beside the fast slowing-down scale sqrt(6 tau)."""
    ch7 = load(7, "model")
    r = Report()
    r.line("thermal albedo, Chapter 7 model (Lamarsh Table 5.2 D and L);")
    r.line("w95 = physical thickness for 95 % of R(inf); fast scale sqrt(6 tau)")
    rows = []
    for mod in ("H2O", "D2O", "Be", "graphite"):
        th = data.nuclear()["diffusion_data"]["moderators_20C"][mod]
        tau = float(data.nuclear()["diffusion_data"]["fast_group"][mod]["tau_cm2"])
        D, L = float(th["D_cm"]), float(th["L_cm"])
        Rinf = ch7.albedo_slab(D, L)
        w95 = brentq(lambda x: ch7.albedo_physical(D, L, x) - 0.95 * Rinf, 1e-3, 10 * L)
        rows.append([mod, D, L, 2 * D / L, Rinf, ch7.extrapolation_distance(D),
                     ch7.albedo_physical(D, L, 10.0), w95, math.sqrt(6 * tau)])
    r.table(["moderator", "D cm", "L cm", "2D/L", "R(inf)", "d_ex", "R(10cm)",
             "w95", "rms6tau"], rows,
            ["", ".2f", ".2f", ".4f", ".3f", ".2f", ".3f", ".1f", ".1f"])
    r.save(OUT + "lesson_albedo.txt")


def resonance():
    """Lessons f-shape, f-nr, f-wr: the 6.674 eV resonance of U-238 alone."""
    res, awr, R = u238_resonances(1000.0)
    E0, Gn, Gg = res[0]
    G = Gn + Gg
    mix = mixture()
    sd = dilution_u238(mix)
    sp = 4.0 * math.pi * (R * 0.1) ** 2
    s0 = model.peak_sigma0(E0, Gn, Gg, awr)
    sg0 = s0 * Gg / G
    r = Report()
    r.kv("E_r", E0, ".5f", "eV")
    r.kv("Gamma_n, Gamma_gamma, Gamma", f"{Gn*1e3:.4f}, {Gg*1e3:.3f}, {G*1e3:.3f}", "", "meV")
    r.kv("sigma_0 (peak total, 0 K)", s0, ".5g", "b")
    r.kv("sigma_gamma,0 = sigma_0 Gg/G", sg0, ".5g", "b")
    r.kv("sigma_p = 4 pi R^2", sp, ".3f", "b")
    r.kv("sigma_d per U-238 atom", sd, ".1f", "b")
    beta = (sp + sd) / s0
    r.kv("beta = (sigma_p + sigma_d)/sigma_0", beta, ".5f")
    r.kv("I_inf = (pi/2) sigma_0 Gg/E_r", model.ri_infinite(E0, Gn, Gg, awr), ".3f", "b")
    r.kv("I_NR closed form, 0 K", model.ri_nr_closed(E0, Gn, Gg, awr, sp + sd), ".3f", "b")
    r.kv("I_WR closed form, 0 K", model.ri_wr_closed(E0, Gn, Gg, awr, sd), ".3f", "b")
    E = np.linspace(E0 - 400 * G, E0 + 400 * G, 400001)
    E = E[E > 0.5]
    for T, lab in ((None, "0 K"), (float(data.reg("slowing08.temperature_K")), "293.6 K")):
        cap, el, _ = model.slbw(E, [res[0]], awr, R, T)
        nr = model.ri_numeric(E, cap, el, sp, sd, "NR")
        wr = model.ri_numeric(E, cap, el, sp, sd, "WR")
        r.kv(f"I_NR, I_WR numeric, {lab}", f"{nr:.3f}, {wr:.3f}", "", "b")
    r.line()
    r.line("practical width and the largest energy loss at E_r")
    r.kv("Gamma_p = Gamma sqrt(sigma_0/(sigma_p+sigma_d))",
         G * math.sqrt(s0 / (sp + sd)), ".4f", "eV")
    for name, A in (("H-1", MASS_RATIO["H-1"]), ("O-16", MASS_RATIO["O-16"]),
                    ("Al-27", MASS_RATIO["Al-27"]), ("U-238", awr)):
        r.kv(f"(1 - alpha) E_r on {name}", (1 - model.alpha(A)) * E0, ".4f", "eV")
    w4 = load(6, "we4_meat")
    meat = w4.meat_densities(w4.geometry())
    sd_meat = (meat["Al-27"] * nxv("Al-27", "sigma_s_free")
               + meat["U-235"] * nxv("U-235", "sigma_s_free")) / meat["U-238"]
    r.line()
    r.line("inside the fuel meat (Chapter 6 densities; others = Al + U-235)")
    r.kv("N U-238, N Al in the meat", f"{meat['U-238']:.4e}, {meat['Al-27']:.4e}")
    r.kv("sigma_d per U-238 in the meat", sd_meat, ".2f", "b")
    gp_meat = G * math.sqrt(s0 / (sp + sd_meat))
    r.kv("Gamma_p in the meat", gp_meat, ".3f", "eV")
    lossU = (1 - model.alpha(awr)) * E0
    r.kv("Gamma_p(meat) / U-238 max loss", gp_meat / lossU, ".2f")
    r.kv("mixture / meat dilution", sd / sd_meat, ".0f")
    r.line()
    r.line("a neutron scattered by U-238 at the peak: chance to land within")
    r.kv("half the natural width (G/2)", (G / 2) / lossU, ".3f")
    r.kv("half the practical width (Gp/2)", (G * math.sqrt(s0 / (sp + sd)) / 2) / lossU, ".3f")
    r.kv("mean loss on U-238 (1-alpha)E/2", lossU / 2, ".4f", "eV")
    r.save(OUT + "lesson_resonance.txt")


def groupavg():
    """Lesson g-balance: one group constant with two weighting spectra."""
    El = float(data.reg("slowing08.thermal_cutoff_eV"))
    Eh = float(data.reg("slowing08.four_group_bounds_eV")[2])
    E0 = float(data.nuclear()["neutron_xs"]["conventions"]["E0_eV"]["value"])
    s0 = nxv("U-235", "sigma_f")
    E = np.geomspace(El, Eh, 200001)
    sig = s0 * np.sqrt(E0 / E)
    w_e = 1.0 / E                                   # 1/E (flat in lethargy)
    avg_e = float(np.trapezoid(sig * w_e, E) / np.trapezoid(w_e, E))
    avg_f = float(np.trapezoid(sig, E) / (Eh - El))
    closed = s0 * math.sqrt(E0) * 2 * (El ** -0.5 - Eh ** -0.5) / math.log(Eh / El)
    r = Report()
    r.line("U-235 fission, 1/v shape, group 0.625 eV - 5.53 keV")
    r.kv("sigma_f at 0.0253 eV", s0, ".1f", "b")
    r.kv("sigma_f at the bottom, top", f"{s0*math.sqrt(E0/El):.2f}, {s0*math.sqrt(E0/Eh):.3f}",
         "", "b")
    r.kv("group value, 1/E weight (numeric)", avg_e, ".3f", "b")
    r.kv("group value, 1/E weight (closed)", closed, ".3f", "b")
    r.kv("group value, flat weight", avg_f, ".3f", "b")
    # the same mistake inside the four-group calculation of the mixture (WE 8-4)
    import we4_fourgroup
    c = we4_fourgroup.solve()[3]
    f = avg_f / avg_e
    nf3, sa3 = float(c["nu_sig_f"][2]), float(c["sig_a"][2])
    fis = nf3 / nu_bar()
    u5 = fis * (1 + nxv("U-235", "sigma_g") / nxv("U-235", "sigma_f"))     # fission + capture, both 1/v
    k0, phi = model.infinite_medium(c["sig_t"], c["S"], c["nu_sig_f"], c["chi"])
    nf = c["nu_sig_f"].copy()
    nf[2] *= f
    k1 = model.infinite_medium(c["sig_t"], c["S"], nf, c["chi"])[0]
    st = c["sig_t"].copy()
    st[2] -= u5 * (1 - f)
    k2 = model.infinite_medium(st, c["S"], nf, c["chi"])[0]
    r.line()
    r.line("the flat average put into group 3 of the four-group mixture")
    r.kv("share of group 3 in the production of neutrons", nf3 * phi[2] / float(np.dot(c["nu_sig_f"], phi)), ".4f")
    r.kv("Sigma_a3, part of U-235", f"{sa3:.5f}, {u5:.5f}", "", "1/cm")
    r.kv("k-inf, right constants", k0, ".4f")
    r.kv("k-inf, only nu Sigma_f3 changed", k1, ".4f")
    r.kv("k-inf, fission and capture of U-235 changed", k2, ".4f")
    r.kv("relative errors of k-inf", f"{100 * (k1 / k0 - 1):+.1f} %, {100 * (k2 / k0 - 1):+.1f} %")
    r.save(OUT + "lesson_groupavg.txt")


def eir():
    return dict(zip(["D1", "D2", "Sa1", "Sa2", "nuSf1", "nuSf2", "S12"],
                    data.reg("hrr_xs2g.fuel_leu_bu0")[:7]))


def iteration():
    """Lessons g-infinite and g-iteration: two-group k-inf and a bare slab."""
    c = eir()
    r = Report()
    r.line("EIR fresh-LEU cell, two groups (IAEA-TECDOC-233 App. F-3)")
    r.kv("phi_1 per fission neutron = 1/(Sa1+S12)", 1 / (c["Sa1"] + c["S12"]), ".4f", "cm")
    r.kv("phi_2 = S12 phi_1 / Sa2", c["S12"] / ((c["Sa1"] + c["S12"]) * c["Sa2"]), ".4f", "cm")
    r.kv("k-inf, closed form", model.two_group_k(c), ".5f")
    r.kv("k-inf, published", data.reg("hrr_xs2g.fuel_leu_bu0")[7], ".6f")
    r.save(OUT + "lesson_iteration.txt")
    slab()


def tilted(c, a, n, its=60):
    """Power iteration of the slab from a source in one half only. Returns the
    factor by which the error of k and the error of the shape fall, and how far
    k is from that of a start that is symmetric with the same even part."""
    h = a / n

    def op(D, sig):
        M = np.zeros((n, n))
        g = D / h ** 2
        for i in range(n):
            M[i, i] = sig + 2 * g + (g if i in (0, n - 1) else 0.0)    # zero flux on the edge
            if i:
                M[i, i - 1] = M[i - 1, i] = -g
        return np.linalg.inv(M)
    G1, G2 = op(c["D1"], c["Sa1"] + c["S12"]), op(c["D2"], c["Sa2"])
    K = (c["nuSf1"] * np.eye(n) + c["nuSf2"] * c["S12"] * G2) @ G1

    def go(F):
        ks, shapes = [], []
        F = F / F.sum()
        for _ in range(its):
            new = K @ F
            ks.append(new.sum())
            F = new / new.sum()
            shapes.append(F)
        return np.array(ks), np.array(shapes)
    one = np.where(np.arange(n) < n // 2, 1.0, 0.0)
    k, sh = go(one)
    k2, _ = go(0.5 * (one + one[::-1]))
    ek = np.abs(k - k[-1])
    es = np.abs(sh - sh[-1]).max(axis=1)
    return ((ek[9] / ek[5]) ** 0.25, (es[9] / es[5]) ** 0.25, float(np.abs(k[:8] - k2[:8]).max()))


def slab():
    """Lesson g-iteration: the bare two-group slab and its convergence."""
    c = eir()
    r = Report()
    a = float(data.reg("slowing08.slab_width_cm"))
    B1 = (math.pi / a) ** 2
    k1, k2, k3 = (model.two_group_k(c, n * n * B1) for n in (1, 2, 3))
    r.line("EIR fresh-LEU cell constants; bare slab, extrapolated width "
           f"{a:g} cm")
    r.line("(no transverse leakage)")
    r.kv("B1^2 = (pi/a)^2", B1, ".5e", "1/cm2")
    r.kv("k analytic (mode 1)", k1, ".5f")
    r.kv("k of mode 3 (B^2 = 9 B1^2)", k3, ".5f")
    r.kv("k of mode 2 (B^2 = 4 B1^2)", k2, ".5f")
    r.kv("dominance ratio k2/k1 (any start)", k2 / k1, ".4f")
    r.kv("k3/k1 (symmetric start)", k3 / k1, ".4f")
    rows = []
    for n in data.reg("slowing08.slab_cells"):
        k, hist, _, _ = model.two_group_slab(c, a, int(n))
        rows.append([int(n), k, len(hist), (k - k1) * 1e5])
    r.table(["cells", "k (FD)", "iterations", "k - k1 (1e-5)"], rows,
            ["d", ".6f", "d", "+.1f"])
    k, hist, _, _ = model.two_group_slab(c, a, 60, tol=1e-12)
    err = [abs(h - k) for h in hist]
    r.line()
    # a start that is not symmetric: the shape needs mode 2 to die, k does not
    rat = tilted(c, a, 60)
    r.line("a start on one side of the slab, 60 cells")
    r.kv("ratio of successive errors of k, iterations 6 to 10", rat[0], ".3f")
    r.kv("the same for the shape of the source", rat[1], ".3f")
    r.kv("largest difference from a centred start in k, iterations 1 to 8", rat[2], ".1e")
    r.line()
    r.line("iteration history, 60 cells (error vs converged k)")
    rows = [[i + 1, hist[i], err[i], err[i] / err[i - 1] if i else float("nan")]
            for i in range(8)]
    r.table(["it", "k", "|k - k_conv|", "ratio"], rows, ["d", ".6f", ".3e", ".4f"])
    r.save(OUT + "lesson_slab.txt")


def collapse_toy():
    """Lesson h-collapse: three toy groups collapsed to two by hand (A-152)."""
    sa = np.array(data.reg("slowing08.toy3_sig_a"), float)
    sd = np.array(data.reg("slowing08.toy3_sig_down"), float)
    nf = np.array(data.reg("slowing08.toy3_nu_sig_f"), float)
    tr = np.array(data.reg("slowing08.toy3_sig_tr"), float)
    p1 = 1.0 / (sa[0] + sd[0])
    p2 = sd[0] * p1 / (sa[1] + sd[1])
    p3 = sd[1] * p2 / sa[2]
    phi = np.array([p1, p2, p3])
    k3 = float(np.dot(nf, phi))
    r = Report()
    r.line("three-group toy library, infinite medium, chi = (1, 0, 0)")
    r.table(["g", "phi_g", "Sa_g phi_g", "nuSf_g phi_g"],
            [[g + 1, phi[g], sa[g] * phi[g], nf[g] * phi[g]] for g in range(3)],
            ["d", ".4f", ".5f", ".5f"])
    r.kv("k-inf, three groups", k3, ".5f")

    def two(w1, w2, lab):
        W = w1 + w2
        saF = (sa[0] * w1 + sa[1] * w2) / W
        sFT = sd[1] * w2 / W
        nfF = (nf[0] * w1 + nf[1] * w2) / W
        trF = (tr[0] * w1 + tr[1] * w2) / W
        DF = (w1 / (3 * tr[0]) + w2 / (3 * tr[1])) / W
        c = {"Sa1": saF, "S12": sFT, "nuSf1": nfF, "Sa2": sa[2], "nuSf2": nf[2],
             "D1": DF, "D2": 1 / (3 * tr[2])}
        return [lab, saF, sFT, nfF, 1 / (3 * trF), DF, model.two_group_k(c)]
    r.line()
    r.line("collapsed fast group (groups 1 + 2) with two weightings")
    r.table(["weights", "Sa_F", "S_F->T", "nuSf_F", "1/3<Str>", "<1/3Str>", "k-inf"],
            [two(p1, p2, "true phi"), two(1.0, 1.0, "equal")],
            ["", ".6f", ".6f", ".6f", ".4f", ".4f", ".5f"])
    r.save(OUT + "lesson_collapse.txt")


def mesh():
    """Lesson h-finegroup: escape across the 6.674 eV resonance vs mesh step."""
    res, awr, R = u238_resonances(1000.0)
    mix = mixture()
    E_top, E_bot = 12.0, 4.0
    T = float(data.reg("slowing08.temperature_K"))

    def escape(du, top=E_top):
        u = model.make_mesh(top, E_bot, [(E_bot, du)])
        E = top * np.exp(-0.5 * (u[:-1] + u[1:]))
        cap, el, _ = model.slbw(E, [res[0]], awr, R, T)
        out = []
        for c in (cap, 0.0 * cap):
            sc = [(MASS_RATIO["H-1"], mix["H-1"] * model.BARN * xs_func("H-1")(E)),
                  (MASS_RATIO["O-16"], mix["O-16"] * model.BARN * xs_func("O-16")(E)),
                  (MASS_RATIO["Al-27"], np.full(len(E), mix["Al-27"] * model.BARN
                                 * nxv("Al-27", "sigma_s_free"))),
                  (MASS_RATIO["U-238"], mix["U-238"] * model.BARN * el)]
            src = np.zeros(len(E))
            src[0] = 1.0
            _, q, _ = model.slowing_down(u, sc, mix["U-238"] * model.BARN * c, src)
            out.append(q[-1])
        return len(E), out[0] / out[1]

    rows = []
    for du in (1e-1, 3e-2, 1e-2, 3e-3, 1e-3, 3e-4, 1e-4):
        rows.append([du, *escape(du)])
    best = rows[-1][2]
    r = Report()
    r.line("escape across the 6.674 eV resonance (12 -> 4 eV, HRR-like mixture)")
    r.table(["du", "bins", "p", "p - p(1e-4)"],
            [x + [x[2] - best] for x in rows], [".0e", "d", ".6f", "+.2e"])
    # the same step with the bin edges shifted: where the peak falls in its bin
    shifted = []
    for du in (1e-1, 3e-2, 2e-2, 1e-2):
        p = [escape(du, E_top * math.exp(-d))[1] for d in np.linspace(0.0, du, 8, endpoint=False)]
        err = [100 * ((1 - x) / (1 - best) - 1) for x in (max(p), min(p))]
        shifted.append([du, 6.674 * du, min(p), max(p), *err])
    r.line()
    r.line("eight positions of the bin edges for each step")
    r.table(["du", "width eV", "p min", "p max", "capture err min %", "max %"], shifted,
            [".0e", ".3f", ".4f", ".4f", "+.1f", "+.1f"])
    r.save(OUT + "lesson_mesh.txt")


def epialpha():
    """Lesson i-epithermal: alpha_e of the mixture at sqrt(5) eV by hand."""
    mix = mixture()
    E = math.sqrt(5.0)
    E0 = float(data.nuclear()["neutron_xs"]["conventions"]["E0_eV"]["value"])
    v = math.sqrt(E0 / E)
    res, awr, R = u238_resonances(1000.0)
    sp8 = 4.0 * math.pi * (R * 0.1) ** 2
    sa = (mix["U-235"] * (nxv("U-235", "sigma_f") + nxv("U-235", "sigma_g"))
          + mix["H-1"] * nxv("H-1", "sigma_g") + mix["O-16"] * nxv("O-16", "sigma_g")
          + mix["Al-27"] * nxv("Al-27", "sigma_g")
          + mix["U-238"] * nxv("U-238", "sigma_g")) * model.BARN * v
    parts = [(mix["H-1"] * float(xs_func("H-1")(E)), MASS_RATIO["H-1"]),
             (mix["O-16"] * float(xs_func("O-16")(E)), MASS_RATIO["O-16"]),
             (mix["Al-27"] * nxv("Al-27", "sigma_s_free"), MASS_RATIO["Al-27"]),
             (mix["U-238"] * sp8, MASS_RATIO["U-238"])]
    ss = sum(n for n, _ in parts) * model.BARN
    xs = sum(n * model.xi(a) for n, a in parts) * model.BARN
    st = ss + sa
    xib = xs / ss
    r = Report()
    r.kv("energy sqrt(5)", E, ".3f", "eV")
    r.kv("1/v factor sqrt(E0/E)", v, ".4f")
    r.kv("Sigma_a (1/v absorbers)", sa, ".4f", "1/cm")
    r.kv("Sigma_s, Sigma_t", f"{ss:.4f}, {st:.4f}", "", "1/cm")
    r.kv("xi-bar", xib, ".4f")
    r.kv("-Sa/(xi St) (q only)", -sa / (xib * st), ".4f")
    r.kv("-Sa/(2 St) (Sigma_t only)", -sa / (2 * st), ".4f")
    r.kv("alpha_e, both terms", -sa / (xib * st) - sa / (2 * st), ".4f")
    r.save(OUT + "lesson_epialpha.txt")


def main():
    for f in (collision, lethargy, mixtures, density, hydrogen_const, asymptotic, weakabs, kernel,
              agevalues, albedo, resonance, groupavg, iteration, collapse_toy, mesh,
              epialpha):
        f()


if __name__ == "__main__":
    main()
