"""Helper B numbers for lessons e2 (beam, heat), f (stopping) and g (yield).
Writes expected/hb_beam.txt, hb_bethe.txt, hb_range.txt, hb_yield.txt.
Only reads the chapter model; nothing here changes model.py or p_*.py."""
from __future__ import annotations

import math

import common  # noqa: F401
from common import data, model as m, Report
import p_yield as py

HBARC = data.constant("hbar_c_MeVfm")          # MeV fm
E2 = data.constant("e2_4pieps0_MeVfm")         # MeV fm
ALPHA = data.constant("alpha")
MC2 = m.ME


def beam_heat() -> None:
    r = Report()
    r.line("Beam and heat: extra hand-check numbers (teaching values)")
    i = 50e-6
    n_s = m.particles_per_s(i)
    n_h = n_s * 3600.0
    r.kv("protons in 1 h at 50 uA", n_h, ".3e")
    r.kv("charge in 1 h", i * 3600.0, ".3f", "C")
    r.kv("amount of protons in 1 h", n_h / m.NA * 1e6, ".3f", "umol")
    r.kv("mass of those protons", n_h / m.NA * 1.00728 * 1e6, ".2f", "ug")
    r.kv("energy per proton, 18 MeV", 18e6 * m.E_CHARGE, ".4e", "J")
    r.kv("power, 50 uA at 18 kV (not MV)", i * 18e3, ".2f", "W")
    r.kv("20 uA at 12 MeV", m.beam_power(20e-6, 12.0), ".0f", "W")
    r.kv("20 uA at 14 MeV", m.beam_power(20e-6, 14.0), ".0f", "W")
    r.kv("10 g of water, 900 W, no cooling", 900.0 / (10 * common.C_WATER), ".1f",
         "K/s")
    r.line()
    r.line("Gaussian spot, d = 10 mm, sigma = d/4")
    d = 1.0                                     # cm
    area = math.pi * (d / 2) ** 2
    sig = d / 4
    pk = 900.0 / (2 * math.pi * sig ** 2)
    r.kv("Gaussian sigma (d/4)", sig * 10, ".2f", "mm")
    r.kv("2 pi sigma^2", 2 * math.pi * sig ** 2, ".4f", "cm2")
    r.kv("peak flux", pk, ".0f", "W/cm2")
    r.kv("share of beam inside r = d/2", 1 - math.exp(-2), ".4f")
    r.kv("flux at r = d/2", pk * math.exp(-2), ".0f", "W/cm2")
    r.kv("FWHM = 2.355 sigma", 2.3548 * sig * 10, ".2f", "mm")
    r.line()
    r.line("Copper foil 25 um: one midpoint step, heat and cooling")
    rho, th = common.RHO_CU, 25e-4
    x = rho * th
    e, s, _ = m.pstar("copper")
    s18 = s[e.index(18.0)]
    r.kv("mass thickness", x * 1e3, ".2f", "mg/cm2")
    r.kv("S copper at 18 MeV (PSTAR)", s18, ".2f", "MeV cm2/g")
    r.kv("Euler: S(18) x thickness", s18 * x, ".4f", "MeV")
    sc = m.s_of("copper", "pstar")
    e_mid = 18.0 - 0.5 * x * s18
    r.kv("midpoint energy", e_mid, ".4f", "MeV")
    r.kv("S at midpoint (PSTAR, linear)", sc(e_mid), ".3f", "MeV cm2/g")
    de = x * sc(e_mid)
    r.kv("midpoint step: energy lost", de, ".4f", "MeV")
    r.kv("Euler error, base midpoint", (s18 * x / de - 1) * 100, "+.2f", "%")
    q3 = 19.8 / (math.pi * 0.25 * th)           # W/cm3
    c_cu = common.C_CU
    k_cu = common.K_CU
    rate = 10086.0 / (rho * c_cu)
    r.kv("heating rate in the foil", 10086.0, ".0f", "W/cm3")
    r.kv("adiabatic rise rate (c from register)", rate, ".0f", "K/s")
    r.kv("time for +100 K", 100.0 / rate * 1e3, ".1f", "ms")
    p = 19.8
    a_, b_ = 0.5, 1.5
    dt = p / (2 * math.pi * k_cu * th) * (math.log(b_ / a_) + 0.5)
    r.kv("radial conduction only: dT centre", dt, ".0f", "K")
    r.kv("  prefactor P/(2 pi k t)", p / (2 * math.pi * k_cu * th), ".1f",
         "K")
    r.kv("  ln(b/a) + 1/2", math.log(b_ / a_) + 0.5, ".4f")
    r.save("companion/ch28/expected/hb_beam.txt")


def bethe_numbers() -> None:
    r = Report()
    t = 18.0
    g = m.gamma(t)
    b2 = 1 - 1 / g ** 2
    b = math.sqrt(b2)
    r.line("Classical impulse picture, 18 MeV proton (hand-check numbers)")
    r.kv("beta^2", b2, ".5f")
    r.kv("beta", b, ".5f")
    r.kv("gamma", g, ".5f")
    c = 2 * E2 ** 2 / (MC2 * b2)                # MeV fm^2
    r.kv("C = 2 (e^2)^2/(m c^2 beta^2)", c, ".1f", "MeV fm2")
    for lab, bb in (("1 angstrom", 1e5), ("0.1 angstrom", 1e4)):
        r.kv("energy transfer at b = " + lab, c / bb ** 2 * 1e6, ".4g",
             "eV")
    tmax = m.tmax(t)
    bmin_k = math.sqrt(c / tmax)
    bmax = g * b * HBARC / (78e-6)
    bmin_q = HBARC / (MC2 * b)
    r.kv("T_max", tmax * 1e3, ".2f", "keV")
    r.kv("b_min kinematic: sqrt(C/Tmax)", bmin_k, ".1f", "fm")
    r.kv("b_min quantum: hbar/(m v)", bmin_q, ".1f", "fm")
    r.kv("b_max = gamma v hbar / I", bmax, ".4g", "fm")
    r.kv("b_max in angstrom", bmax / 1e5, ".3f")
    r.kv("W_min = C/b_max^2", c / bmax ** 2 * 1e6, ".2e", "eV")
    r.line()
    pre = m.K_BETHE * m.MATERIALS["water"]["Z_A"] / b2
    lb = math.log(bmax / bmin_k)
    lq = math.log(bmax / bmin_q)
    lbethe = 0.5 * math.log(
        2 * MC2 * b2 * g ** 2 * tmax / (78e-6) ** 2)
    r.kv("prefactor K Z/A / beta^2", pre, ".3f", "MeVcm2/g")
    r.kv("ln(bmax/bmin), kinematic", lb, ".3f")
    r.kv("ln(bmax/bmin), quantum", lq, ".3f")
    r.kv("ln term of Bethe", lbethe, ".3f")
    r.kv("S with kinematic b_min", pre * lb, ".2f", "MeVcm2/g")
    r.kv("S with quantum b_min", pre * lq, ".2f", "MeVcm2/g")
    r.kv("S Bethe (ln - beta^2)", pre * (lbethe - b2), ".2f", "MeVcm2/g")
    r.kv("S PSTAR", 28.40, ".2f", "MeVcm2/g")
    r.kv("kinematic vs PSTAR, base PSTAR", (pre * lb / 28.40 - 1) * 100,
         "+.1f", "%")
    r.kv("quantum vs PSTAR, base PSTAR", (pre * lq / 28.40 - 1) * 100,
         "+.1f", "%")
    r.kv("ln(beta/(2 alpha))", math.log(b / (2 * ALPHA)), ".3f")
    r.kv("alpha/beta (Bohr kappa)", ALPHA / b, ".4f")
    r.kv("minimum number of collisions", t / tmax, ".0f")
    r.kv("beta^2 term", b2, ".4f")
    r.line()
    r.line("Water against copper at 18 MeV")
    # water versus copper at 18 MeV
    zw, zc = m.MATERIALS["water"]["Z_A"], m.MATERIALS["copper"]["Z_A"]
    ic = m.MATERIALS["copper"]["I"] * 1e-6
    lc = 0.5 * math.log(2 * MC2 * b2 * g ** 2 * tmax / ic ** 2)
    r.kv("Z/A water", zw, ".4f")
    r.kv("Z/A copper", zc, ".4f")
    r.kv("Z/A ratio water/copper", zw / zc, ".4f")
    r.kv("ln term copper (I 322 eV)", lc, ".3f")
    r.kv("ln term ratio water/copper", (lbethe - b2) / (lc - b2), ".4f")
    r.kv("S ratio from formula", zw / zc * (lbethe - b2) / (lc - b2),
         ".4f")
    r.kv("S ratio PSTAR 28.40/17.53", 28.40 / 17.53, ".4f")
    r.kv("linear S water 18 MeV", 28.40 * 1.0, ".1f", "MeV/cm")
    r.kv("linear S copper 18 MeV", 17.53 * common.RHO_CU, ".1f", "MeV/cm")
    r.line()
    r.line("Ratio trick for nickel at 12 MeV (neighbours Fe and Cu)")
    r.kv("iron PSTAR/Bethe at 12 MeV", m.shell_ratio("iron", 12.0), ".4f")
    r.kv("copper PSTAR/Bethe at 12 MeV", m.shell_ratio("copper", 12.0),
         ".4f")
    r.kv("nickel ratio, 2/3 of the way", m.shell_ratio_z("nickel", 12.0),
         ".4f")
    r.kv("nickel: Bethe x ratio", m.s_metal("nickel")(12.0), ".2f",
         "MeVcm2/g")
    r.line()
    r.line("Water against oxygen per electron (lesson g-yield)")
    t = 10.0
    w = 2 * m.ME * (m.gamma(t) ** 2 - 1)
    r.kv("2 m c2 beta2 gamma2 at 10 MeV", w * 1e6, ".0f", "eV")
    r.kv("ln ratio, I 75 eV against 95 eV",
         math.log(w * 1e6 / 75.0) / math.log(w * 1e6 / 95.0), ".4f")
    r.kv("10/8 x that ratio", 1.25 * math.log(w * 1e6 / 75.0) /
         math.log(w * 1e6 / 95.0), ".3f")
    r.save("companion/ch28/expected/hb_bethe.txt")


def range_numbers() -> None:
    r = Report()
    e, s, rng = m.pstar("water")
    r.line("Range by hand: trapezoid on 1/S, water (PSTAR)")
    pts = [3.0, 5.0, 8.0, 12.0, 18.0]
    rows, tot = [], 0.0
    for a, b in zip(pts[:-1], pts[1:]):
        fa = 1 / s[e.index(a)]
        fb = 1 / s[e.index(b)]
        piece = (b - a) * (fa + fb) / 2
        tot += piece
        rows.append([f"{a:.0f}-{b:.0f}", fa, fb, piece])
    r.table(["interval", "1/S lo", "1/S hi", "piece g/cm2"], rows,
            ["s", ".6f", ".6f", ".5f"])
    r.kv("sum 3 to 18 MeV", tot, ".5f", "g/cm2")
    r3 = rng[e.index(3.0)]
    r.kv("R(3 MeV) PSTAR", r3, ".4f", "g/cm2")
    r.kv("R(18) = R(3) + sum", r3 + tot, ".4f", "g/cm2")
    r.kv("PSTAR R(18)", rng[e.index(18.0)], ".4f", "g/cm2")
    r.kv("difference, base PSTAR", ((r3 + tot) / rng[e.index(18.0)] - 1) *
         100, "+.2f", "%")
    p3 = 0.770
    r.kv("power-law start 3/((1+p) S)", 3.0 / ((1 + p3) * s[e.index(3.0)]),
         ".5f", "g/cm2")
    p18 = 0.815
    r.kv("1 + p from slope at 18 MeV", 1 + p18, ".3f")
    r.kv("R(18)/R(6)", rng[e.index(18.0)] / rng[e.index(6.0)], ".3f")
    r.kv("R(14)/R(7) (doubling)", rng[e.index(14.0)] / rng[e.index(7.0)],
         ".3f")
    r.kv("2^1.78", 2 ** 1.78, ".3f")
    r.line()
    r.line("Straggling by hand: power-law estimate of sigma_R")
    w = m.OMEGA2 * m.MATERIALS["water"]["Z_A"]
    s18 = s[e.index(18.0)]
    p = 0.78
    sig2 = w * 18.0 / ((1 + 3 * p) * s18 ** 3)
    r.kv("w = Omega2 Z/A (water)", w, ".5f", "MeV2 cm2/g")
    r.kv("S(18)^3", s18 ** 3, ".0f")
    r.kv("sigma_R power law (p 0.78)", math.sqrt(sig2), ".5f", "g/cm2")
    r.kv("sigma_R numerical (p_stopping)", 0.00446, ".5f", "g/cm2")
    r.kv("sigma_R in micrometre (rho 1)", 0.00446 * 1e4, ".1f", "um")
    r.kv("sigma_E / E after Cu foil", 40.05e-3 / 17.604 * 100, ".3f", "%")
    r.kv("depth 18 to 3 MeV in mm of water", 3.370, ".2f", "mm")
    r.kv("R(3 MeV) in mm of water", r3 * 10, ".2f", "mm")
    r.kv("S(last step) from ratio 8.22", 28.4 * 8.22, ".1f",
         "MeVcm2/g")
    r.kv("beta^2 ratio 18 MeV / 1 MeV", 0.03729 / 0.00213, ".1f")
    r.line()
    r.line("Range differences: water and copper (PSTAR CSDA ranges)")
    ec, _, rc = m.pstar("copper")
    rows = []
    for t_ in (9.0, 12.0, 14.0, 16.0, 18.0):
        rows.append([t_, rng[e.index(t_)], rng[e.index(t_)] * 10,
                     rc[ec.index(t_)], rc[ec.index(t_)] / common.RHO_CU * 1e4])
    r.table(["T MeV", "water g/cm2", "water mm", "Cu g/cm2", "Cu um"], rows,
            [".0f", ".4f", ".2f", ".4f", ".0f"])
    for t_ in (14.0, 12.0):
        dw = rng[e.index(18.0)] - rng[e.index(t_)]
        dc = rc[ec.index(18.0)] - rc[ec.index(t_)]
        r.kv(f"degrade 18 -> {t_:.0f}: water", dw * 10, ".2f", "mm")
        r.kv(f"degrade 18 -> {t_:.0f}: copper", dc / common.RHO_CU * 1e4, ".0f",
             "um")
    r.kv("foil share of Cu range (22.4 mg/cm2)", 0.0224 / rc[ec.index(18.0)]
         * 100, ".2f", "%")
    r.save("companion/ch28/expected/hb_range.txt")


def yield_numbers() -> None:
    r = Report()
    r.line("Yield: step size, windows, saturation (extra numbers)")
    tab = py.table("O18")
    sw = py.stop("water")
    rows = []
    y18 = py.y_per_proton("O18", 18.0, 3.0)
    for h in (3.0, 1.0, 0.5, 0.1, 0.01):
        y = m.thick_yield(tab, 18.0, 3.0, sw, 0.98, py.A_ATOM["water"],
                          step=h)
        rows.append([h, y, (y / y18 - 1) * 100])
    r.table(["step MeV", "Y/proton", "diff % vs step 0.01"], rows,
            [".2f", ".4e", "+.2f"])
    r.line()
    r.line("Integrand and slab at two energies (O-18 in water)")
    nrho = m.NA * 0.98 / py.A_ATOM["water"]
    r.kv("N_A theta / A (water)", nrho, ".4e", "1/g")
    for e_ in (8.0, 18.0):
        s_ = sw(e_)
        sg = m.interp(e_, *tab)
        r.kv(f"sigma at {e_:.0f} MeV", sg, ".1f", "mb")
        r.kv(f"S at {e_:.0f} MeV", s_, ".2f", "MeVcm2/g")
        r.kv(f"integrand n sigma/S at {e_:.0f}", nrho * sg * 1e-27 / s_,
             ".3e", "1/MeV")
        r.kv(f"dE per 0.5 mg/cm2 slab at {e_:.0f}", s_ * 5e-4, ".5f",
             "MeV")
        r.kv(f"reactions per slab at {e_:.0f}", nrho * sg * 1e-27 * 5e-4,
             ".3e")
    r.kv("protons per reaction", 1 / y18, ".0f")
    r.kv("slab 8 MeV / slab 18 MeV, reactions per mg",
         m.interp(8.0, *tab) / m.interp(18.0, *tab), ".2f")
    for a, b in ((18.0, 12.0), (12.0, 8.0), (8.0, 3.0)):
        y = m.thick_yield(tab, a, b, sw, 0.98, py.A_ATOM["water"])
        r.kv(f"share of yield {a:.0f}->{b:.0f} MeV", y / y18 * 100,
             ".1f", "%")
    yb = m.thick_yield(tab, 18.0, 3.0, sw, 0.98, py.A_ATOM["water"])
    y17 = m.thick_yield(tab, 17.0, 3.0, sw, 0.98, py.A_ATOM["water"])
    r.kv("dlnY/dlnE_in, finite step 17 -> 18 (mean over the step; at 18: 0.63)", (math.log(yb / y17)) /
         (math.log(18.0 / 17.0)), ".3f")
    r.line()
    r.line("Windows: wider and lower ranges (relative to the chosen window)")
    rows = []
    for name, (key, mat, rx, prod, theta, win, i_, th_) in py.TARGETS.items():
        if name == "O18":
            continue
        y0 = py.y_per_proton(name, *win)
        yw = py.y_per_proton(name, 18.0, win[1])
        yl = py.y_per_proton(name, win[0], win[1] - 2.0)
        rows.append([name, f"{win[0]:.0f}->{win[1]:.0f}", y0,
                     f"18->{win[1]:.0f}", yw, yw / y0, yl / y0])
    r.table(["target", "window", "Y chosen", "wide", "Y wide", "ratio",
             "lower-2 ratio"], rows,
            [".4s", "s", ".4e", "s", ".4e", ".2f", ".2f"])
    r.line()
    r.line("Time to approach saturation")
    rows = []
    prods = {"O18": "F-18", "Ni64": "Cu-64", "Zn68": "Ga-68",
             "Y89": "Zr-89"}
    for n_, p_ in prods.items():
        th_s = data.half_life(p_, "s")
        rows.append([p_, th_s / 3600.0, 3.3219 * th_s / 3600.0])
    r.table(["product", "T_half h", "t(90 %) h"], rows,
            [".5s", ".3f", ".1f"])
    r.line()
    rows = []
    for k in (0.25, 0.5, 1.0, 2.0, 3.0, 4.0, 5.0):
        rows.append([k, 1 - 2 ** (-k)])
    r.table(["t/T", "1-2^(-t/T)"], rows, [".2f", ".4f"])
    lam_t = math.log(2) * 2.0 / 12.7006
    r.kv("Cu-64 2 h: lambda t", lam_t, ".5f")
    r.kv("Cu-64 2 h: exact factor", 1 - math.exp(-lam_t), ".5f")
    r.kv("linear estimate over exact", (lam_t / (1 - math.exp(-lam_t)) - 1)
         * 100, "+.1f", "%")
    r.kv("F-18 4 h factor", 1 - 2 ** (-240 / 109.77), ".3f")
    r.kv("F-18 2 h factor", 1 - 2 ** (-120 / 109.77), ".3f")
    r.line()
    r.line("Computed against the register (two O-18 targets)")
    yf = py.y_per_proton("O18", m.energy_after(
        18.0, 25e-4 * common.RHO_CU, m.s_of("copper", "pstar")), 3.0)
    two = 2 * m.eob_activity(yf, 50e-6, 3600.0,
                             data.half_life("F-18", "s")) / 1e9
    r.kv("computed two targets (after the foil)", two, ".1f", "GBq")
    r.kv("register", 333.0, ".1f", "GBq")
    r.kv("computed/register", two / 333.0, ".3f")
    r.kv("(register - computed)/register", (333.0 - two) / 333.0 * 100,
         ".1f", "%")
    r.kv("with +8 % sigma: computed/register", two * 1.08 / 333.0, ".3f")
    r.line()
    r.line("Rehearsal day of Chapter 1 (A_sat without and with the foil)")
    th = data.half_life("F-18", "s")
    for lab, yy in (("no foil", y18), ("foil", yf)):
        sat = m.sat_activity(yy, 50e-6) / 1e9
        for a in (45.5, 9.0, 7.2):
            t = -th * math.log2(1 - a / sat) / 60
            r.kv(f"{lab}: minutes for {a} GBq at 50 uA", t, ".2f", "min")
    sat = m.sat_activity(y18, 50e-6) / 1e9
    r.kv("ln-form check, 45.5 GBq: -(T/ln2) ln(1-A/Asat)",
         -th / 60 / math.log(2) * math.log(1 - 45.5 / sat), ".2f", "min")
    r.kv("T/ln2 for F-18", th / 60 / math.log(2), ".1f", "min")
    r.save("companion/ch28/expected/hb_yield.txt")


if __name__ == "__main__":
    beam_heat()
    bethe_numbers()
    range_numbers()
    yield_numbers()
