"""Lessons d-doping, d-lag and d-uniform: neutron transmutation doping of
silicon, 30Si(n,g)31Si -> 31P.

  doping   Si-30 atoms per cm3, phosphorus needed for a target resistivity,
           the thermal fluence and the time at the Chapter 26 positions
  lag      Si-31 is the intermediate: how much of the phosphorus has not yet
           been born at end of irradiation, the wait, the activity per cm3
  uniform  radial flux inside the ingot (modified Bessel I0) and the axial
           cosine, and what flattens neither

Outputs: expected/l_d_doping.txt, l_d_lag.txt, l_d_uniform.txt
"""
from __future__ import annotations

import math

import common as c
from common import Report, data, load, m

m6 = load(6, "model")
POSITIONS = ["graphite_row", "flux_trap_average", "in-core_fuel_avg", "pneumatic_tube"]


def silicon():
    r = c.reg("ntd")
    na = data.constant("NA_per_mol")
    rho = float(data.nuclear()["density"]["Si"]["value"])
    th30 = c.theta("Si-30")
    n_si = rho * na / c.aw("Si")
    n30 = n_si * th30
    s0 = c.xs("Si-30", "sigma_g")
    q0 = float(data.nuclear()["k0_library"]["Si-30_capture"]["Q0"])     # measured
    return {"r": r, "rho": rho, "n_si": n_si, "n30": n30, "s0": s0, "i0": q0 * s0,
            "q0": q0, "q0_atlas": c.xs("Si-30", "I_g") / s0,
            "e": data.constant("e_C"), "lam31": math.log(2) / data.half_life("Si-31", "s")}


# [start: q0sum]
def q0_from_resonances(kernels_ev, energies_ev, s0_b, a_ratio, e_cd=0.5):
    """Q0 = 1/v tail + sum of narrow resonances: each adds
    2 pi^2 lambdabar^2 (g Gn Gg / G) / E to the resonance integral."""
    hc, mc2 = 197.3269804, data.constant("m_n_c2_MeV")           # MeV fm, MeV
    tail = 2 * math.sqrt(0.0253 / e_cd)
    total = 0.0
    for k, e in zip(kernels_ev, energies_ev):
        lam2 = hc ** 2 / (2 * mc2 * e * 1e-6) * ((a_ratio + 1) / a_ratio) ** 2 / 100.0   # b
        total += 2 * math.pi ** 2 * lam2 * k / e
    return tail, total / s0_b
# [end: q0sum]


# [start: fluence]
def needed_n(rho_ohm_cm, mobility, e_c):
    """Phosphorus (donor) concentration for a resistivity: n = 1/(q mu rho)."""
    return 1.0 / (e_c * mobility * rho_ohm_cm)


def thermal_fluence(n_p, n30, s0_b, epi_factor):
    """phi_th t that makes n_p phosphorus per cm3: n_p / (N30 sigma0 (1+Q0/f))."""
    return n_p / (n30 * s0_b * m.BARN * epi_factor)
# [end: fluence]


def doping():
    s = silicon()
    r = s["r"]
    rep = Report()
    rep.kv("Si density (g/cm3), NIST", s["rho"], ".3f")
    rep.kv("Si atoms per cm3", s["n_si"], ".5e")
    rep.kv("Si-30 abundance (atom fraction)", c.theta("Si-30"), ".5f")
    rep.kv("Si-30 atoms per cm3  N30", s["n30"], ".5e")
    rep.kv("sigma0 Si-30 (b)", s["s0"], ".3f")
    rep.kv("Q0 Si-30, measured (k0 data base)", s["q0"], ".3f")
    rep.kv("I0 = Q0 sigma0 (b)", s["i0"], ".3f")
    rep.kv("N30 sigma0 (per unit thermal fluence, cm3 each n/cm2)", s["n30"] * s["s0"] * m.BARN, ".5e")
    rep.kv("mobility (teaching value, cm2/(V s))", r["mobility_cm2_per_Vs"], ".0f")
    rep.line()
    rows = []
    for rho in (1.0, 10.0, 30.0, 100.0, 300.0):
        n = needed_n(rho, r["mobility_cm2_per_Vs"], s["e"])
        rows.append([rho, n, thermal_fluence(n, s["n30"], s["s0"], 1.0)])
    rep.table(["rho ohm cm", "P per cm3", "fluence n/cm2"], rows,
              [".0f", ".3e", ".3e"])
    rep.line()
    n = needed_n(r["rho_target_ohm_cm"], r["mobility_cm2_per_Vs"], s["e"])
    rep.line(f"target {r['rho_target_ohm_cm']:g} ohm cm: P = {n:.4e} per cm3")
    rows = []
    for pn in POSITIONS:
        pos = c.position(pn)
        e = 1 + s["q0"] / pos["f"]
        fl = thermal_fluence(n, s["n30"], s["s0"], e)
        rows.append([pn, pos["phi_th"], pos["f"], e, fl, fl / pos["phi_th"] / 3600.0,
                     (e - 1) / e * 100])
    rep.table(["position", "phi_th", "f", "1+Q0/f", "fluence", "t h",
               "epi %"], rows, ["s", ".3e", ".1f", ".4f", ".3e", ".3f", ".1f"])
    rep.line("epi share = (1+Q0/f - 1)/(1+Q0/f): part of the phosphorus made")
    rep.line("by epithermal neutrons (base: all phosphorus made)")
    rep.line()
    rep.line("two values of Q0 for one nucleus")
    rep.kv("Q0 of the Atlas, 0.63 b / 0.107 b", s["q0_atlas"], ".3f")
    res = data.nuclear()["si30_resonances"]
    a = 29.97377 * 931.49410242 / data.constant("m_n_c2_MeV")
    en = [e * 1e3 for e in res["E_keV"]]
    rows = []
    for nm, k in res["kernel_eV"].items():
        tail, r_sum = q0_from_resonances(k, en, s["s0"], a)
        rows.append([nm, tail, r_sum, tail + r_sum])
    rep.table(["resonance kernels of", "1/v tail", "resonances", "Q0"], rows, ["s", ".3f", ".3f", ".3f"])
    f = c.position("graphite_row")["f"]
    rep.kv("graphite row: rate with the Atlas Q0 over rate used", (1 + s["q0_atlas"] / f) / (1 + s["q0"] / f), ".4f")
    lib = data.nuclear()["k0_library"]["Si-30_capture"]
    au = c.analyte("Au-198")
    s0_k = (lib["k0"] * c.aw("Si") * au["th"] * au["gam"] * au["s0"]
            / (au["M"] * c.theta("Si-30") * data.nuc("Si-31")["gammas"][0]["I_pct"] / 100.0))
    rep.kv("sigma0 from k0 of the data base, present photon probability (b)", s0_k, ".4f")
    kr = data.nuclear()["ntd_reference"]
    rep.kv("K = fluence x rho, thermal only", thermal_fluence(needed_n(1.0, r["mobility_cm2_per_Vs"], s["e"]), s["n30"], s["s0"], 1.0), ".4e")
    rep.kv("K of the agency report for the Maxwellian flux at 20.46 C", kr["K_maxwellian"], ".4e")
    rep.save("companion/ch31/expected/l_d_doping.txt")


def lag():
    s = silicon()
    r = s["r"]
    lam = s["lam31"]
    pos = c.position(r["position"])
    n = needed_n(r["rho_target_ohm_cm"], r["mobility_cm2_per_Vs"], s["e"])
    e = 1 + s["q0"] / pos["f"]
    rate_vol = s["n30"] * s["s0"] * m.BARN * pos["phi_th"] * e   # atoms per cm3 per s
    t_irr = n / rate_vol
    rep = Report()
    rep.line("position " + pos["name"])
    rep.kv("lambda Si-31 (1/s)", lam, ".5e")
    rep.kv("half-life Si-31 (min)", data.half_life("Si-31", "min"), ".2f")
    rep.kv("P production rate per cm3 (1/(cm3 s))", rate_vol, ".4e")
    rep.kv("irradiation time for target (s)", t_irr, ".1f")
    rep.kv("irradiation time for target (h)", t_irr / 3600, ".4f")
    x = lam * t_irr
    rep.kv("lambda t_irr", x, ".4f")
    rep.kv("Si-31 / final P at EOB", m.si31_fraction_at_eob(lam, t_irr), ".4f")
    rep.kv("Si-31 activity at EOB (Bq/cm3)", rate_vol * (-math.expm1(-x)), ".4e")
    rep.kv("saturation activity N30 sigma phi (Bq/cm3)", rate_vol, ".4e")
    rep.kv("wait to Si-31 = residual x final P (h)",
           m.wait_for_residual(lam, t_irr, r["wait_residual_fraction"]) / 3600, ".3f")
    rep.kv("residual fraction used", r["wait_residual_fraction"], ".1e")
    vol = math.pi * (r["ingot_diameter_cm"][1] / 2) ** 2 * r["ingot_length_cm"]
    rep.kv("ingot volume, diameter %g cm x %g cm (cm3)" % (r["ingot_diameter_cm"][1], r["ingot_length_cm"]), vol, ".1f")
    rep.kv("Si-31 activity of the whole ingot at EOB (TBq)",
           rate_vol * (-math.expm1(-x)) * vol / 1e12, ".2f")
    rep.kv("Si-31 share of final P at EOB of a one-hour irradiation",
           m.si31_fraction_at_eob(lam, 3600.0), ".4f")
    rep.kv("P fraction present at EOB (base: final P)",
           1 - m.si31_fraction_at_eob(lam, t_irr), ".4f")
    rep.kv("resistivity read at EOB if all Si-31 were counted absent (ohm cm)",
           r["rho_target_ohm_cm"] / (1 - m.si31_fraction_at_eob(lam, t_irr)), ".1f")
    rep.line()
    rows = []
    for ti_h in (0.5, 1.0, 1.31, 3.0, 10.0, 24.0, 72.0):
        ti = ti_h * 3600
        rows.append([ti_h, lam * ti, m.si31_fraction_at_eob(lam, ti),
                     m.wait_for_residual(lam, ti, r["wait_residual_fraction"]) / 3600])
    rep.table(["t_irr h", "lam t", "Si-31/P at EOB", "wait h"], rows,
              [".2f", ".4f", ".4f", ".2f"])
    rep.line()
    rep.line("P present / final P at time t after START (t_irr = target time)")
    rows = []
    for tt in (1.5, 2.0, 4.0, 8.0, 16.0, 26.0):
        rows.append([tt, m.p_fraction_at(lam, t_irr, tt * 3600)])
    rep.table(["t h", "P fraction"], rows, [".1f", ".5f"])
    rep.save("companion/ch31/expected/l_d_lag.txt")


def si_diffusion(s):
    """Thermal diffusion of natural silicon at the inlet temperature:
    returns the dict of the quantities printed by uniform()."""
    t_k = data.reg("hrr.inlet_temperature") + 273.15
    a_si = c.aw("Si") / (data.constant("m_n_c2_MeV") / 931.49410242)
    mu_l = 2.0 / (3.0 * a_si)
    ss = s["n_si"] * c.xs_el("Si", "sigma_s_bound") * m.BARN
    sa = s["n_si"] * c.xs_el("Si", "sigma_a") * m.BARN
    s_tr = ss * (1 - mu_l)
    ratio_v = m6.v_mean(t_k) / 2200.0
    d_n = ratio_v / (3 * s_tr)          # D with the mean-speed factor, cm
    return {"a_si": a_si, "mu_l": mu_l, "ss": ss, "sa": sa, "s_tr": s_tr,
            "ratio_v": ratio_v, "d_n": d_n, "l_dif": math.sqrt(d_n / sa)}


def uniform():
    s = silicon()
    r = s["r"]
    q = si_diffusion(s)
    a_si, mu_l, ss, sa = q["a_si"], q["mu_l"], q["ss"], q["sa"]
    s_tr, ratio_v, d_n, l_dif = q["s_tr"], q["ratio_v"], q["d_n"], q["l_dif"]
    rep = Report()
    rep.kv("mass ratio A = M/m_n of Si", a_si, ".3f")
    rep.kv("mean cosine mu_L = 2/(3A)", mu_l, ".5f")
    rep.kv("Sigma_s (1/cm)", ss, ".5f")
    rep.kv("Sigma_a at 2200 m/s (1/cm)", sa, ".6f")
    rep.kv("Sigma_tr = Sigma_s (1 - mu_L)", s_tr, ".5f")
    rep.kv("vbar / v0 at inlet temperature", ratio_v, ".4f")
    rep.kv("D for n v0 balance = (vbar/v0)/(3 Sigma_tr) (cm)", d_n, ".4f")
    rep.kv("L = sqrt(D/Sigma_a) (cm)", l_dif, ".3f")
    rep.line()
    rows = []
    for dia in r["ingot_diameter_cm"]:
        R = dia / 2
        rows.append([dia, R / l_dif, m.bessel_i0(R / l_dif),
                     m.ingot_axis_over_surface(R, l_dif),
                     (1 - m.ingot_axis_over_surface(R, l_dif)) * 100])
    rep.table(["diameter cm", "R/L", "I0(R/L)", "axis/surface", "dip %"], rows,
              [".1f", ".4f", ".4f", ".4f", ".2f"])
    rep.line("dip = 1 - axis/surface (base: surface flux); surface flux fixed")
    rep.line()
    h_e = (data.reg("hrr.active_height") / 10.0
           + 2 * data.reg("hrr.axial_reflector_savings_cm"))
    rep.kv("extrapolated height H_e (cm) = 60 + 2 x 8", h_e, ".1f")
    rows = []
    for ell in (10.0, 15.0, 20.0, 30.0, 40.0):
        end = math.cos(math.pi * (ell / 2) / h_e)
        rows.append([ell, end, (1 - end) * 100, (1 - end) / (1 + end) * 100])
    rep.table(["ingot length cm", "end/centre", "drop %", "half-range %"], rows,
              [".1f", ".4f", ".2f", ".2f"])
    rep.line("drop = 1 - end/centre (base: centre); half-range = (max-min)/(max+min)")
    ell = r["ingot_length_cm"]
    x = math.pi * ell / 2 / h_e
    rep.kv("mean flux over the %g cm ingot (base: mid-place flux)" % ell, math.sin(x) / x, ".4f")
    ax15 = m.ingot_axis_over_surface(7.5, l_dif)
    rep.kv("axis and end together, 15 cm x %g cm (base: surface at mid-length)" % ell, ax15 * math.cos(x), ".4f")
    for tol in (0.05, 0.10):
        rep.kv(f"longest ingot with end/centre >= {1 - tol:.2f} (cm)",
               2 * h_e / math.pi * math.acos(1 - tol), ".2f")
    # flipping / scanning of a cosine profile leaves its shape
    z0, b = 6.0, 20.0
    prof = [(math.cos(math.pi * (z0 + s_) / h_e) + math.cos(math.pi * (z0 - s_) / h_e)) / 2
            for s_ in (-20.0, 0.0, 20.0)]
    rep.line()
    rep.line("flipping the ingot end for end (offset z0 = 6 cm): ends, centre")
    rep.line(f"  {prof[0]:.5f} {prof[1]:.5f} {prof[2]:.5f}; end/centre "
             f"{prof[0] / prof[1]:.5f} = cos(pi 20/H_e) = "
             f"{math.cos(math.pi * 20 / h_e):.5f}")
    rep.save("companion/ch31/expected/l_d_uniform.txt")


def main():
    doping()
    lag()
    uniform()


if __name__ == "__main__":
    main()
