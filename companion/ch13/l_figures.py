"""Plot data and the few printed numbers of the lesson figures of Chapter 13.

No new physics: every curve comes from the functions of model.py, from the
ANL tables of the register or from a formula written in the lesson.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import solve_ivp

import void
from common import data, feedback, kin, model, solver_opts, thermal, thermal_parts
from hb_lags import A1, A2, LAM, T1, T2
from homayoun.chapters import load
from homayoun.report import Report, write_csv

DAT = "diagrams/data/"


def slow_opts() -> dict:
    """Solver options for runs of minutes: steps of up to 5 s, tolerances kept."""
    o = solver_opts()
    o["max_step"] = 5.0
    return o

KB = 8.617333262e-5                                   # eV/K


def ten_cents(rep):
    """0.10 $ step from 10 MW: with feedback and without it."""
    k, th, fb = kin(), thermal(), feedback()
    pk = model.reference_kinetics()
    rho = 0.10 * k.beta
    r = model.simulate(k, th, fb, 10e6, 600.0, rho_ext=model.step(rho), **slow_opts())
    t = np.unique(np.concatenate([np.geomspace(0.01, 2, 30), np.linspace(2, 600, 300)]))
    nof = pk.step_exact(rho, k, t) * 10
    Tf0, Tc0 = model.steady_temps(10e6, th)
    rows = [[x, r.at("P", x) / 1e6, n, r.at("Tf", x) - Tf0, r.at("Tc", x) - Tc0]
            for x, n in zip(t, nof)]
    write_csv(DAT + "ch13-tencents.csv", ["t", "p", "nofb", "dtf", "dtc"], rows)
    rep.line("0.10 $ step from 10 MW: power, MW, and temperature rise, K")
    tab = []
    for x in (1.0, 10.0, 60.0, 120.0, 300.0, 600.0):
        tab.append([x, float(pk.step_exact(rho, k, [x])[0]) * 10, r.at("P", x) / 1e6,
                    r.at("Tf", x) - Tf0, r.at("Tc", x) - Tc0])
    rep.table(["t s", "no feedback", "feedback", "fuel", "water"], tab,
              [".0f", ".2f", ".3f", ".2f", ".2f"])
    rep.line()


def final_state(rep):
    """The same 72.75 pcm step with altered delayed-neutron data."""
    k, th, fb = kin(), thermal(), feedback()
    rho = 0.10 * k.beta
    sets = {"ANL": k,
            "beta x 2": model.make_kin([2 * b for b in k.beta_i], k.lam, k.Lam),
            "lambda x 3": model.make_kin(k.beta_i, [3 * x for x in k.lam], k.Lam)}
    t = np.unique(np.concatenate([np.geomspace(0.01, 2, 30), np.linspace(2, 400, 250)]))
    cols, tab = [], []
    for name, ks in sets.items():
        r = model.simulate(ks, th, fb, 10e6, 2400.0, rho_ext=model.step(rho), **slow_opts())
        cols.append([r.at("P", x) / 1e6 for x in t])
        tab.append([name, r.at("P", 1.0) / 1e6, r.at("P", 60.0) / 1e6, r.P[-1] / 1e6])
    write_csv(DAT + "ch13-final.csv", ["t", "a", "b", "c"], [list(x) for x in zip(t, *cols)])
    rep.line("72.75 pcm step from 10 MW, three delayed-neutron data sets, MW")
    rep.table(["data", "P(1 s)", "P(60 s)", "P(2400 s)"], tab, ["s", ".3f", ".3f", ".3f"])
    rep.line()


def doppler_line(rep):
    """6.67 eV resonance of U-238 at two temperatures, flux of a mixture with
    520 b of background per atom (narrow-resonance form)."""
    m8 = load(8, "model")
    rows, awr, R = load(8, "figdata").u238_resonances()
    res = [rows[0]]
    E = np.linspace(5.6, 7.8, 8801)
    out, integ = [], []
    for T in (293.6, 600.0):
        cap, el, sp = m8.slbw(E, res, awr, R, T)
        f = (sp + 520.0) / (cap + el + 520.0)
        out += [cap / 1000, cap * f]
        integ.append(float(np.trapezoid(cap * f / E, E)))
    i = range(0, len(E), 20)
    write_csv(DAT + "ch13-dopplerline.csv", ["E", "s1", "r1", "s2", "r2"],
              [[E[j], *[max(o[j], 1e-4) for o in out]] for j in i])
    rep.line("6.67 eV resonance of U-238, 520 b of background per atom")
    rep.kv("peak cross-section at 293.6 K", max(out[0]), ".2f", "kb")
    rep.kv("peak cross-section at 600 K", max(out[2]), ".2f", "kb")
    rep.kv("capture integral at 293.6 K", integ[0], ".2f", "b")
    rep.kv("capture integral at 600 K", integ[1], ".2f", "b")
    rep.kv("  ratio", integ[1] / integ[0], ".3f")
    rep.line("centre and edge, b: sigma, sigma x flux of the figure, and the short")
    rep.line("form sigma sigma_d / (sigma + sigma_d) with sigma_d = 520 b")
    rows = []
    for name, e0 in (("centre", 6.67), ("edge", 6.80)):
        j = int(np.argmin(abs(E - e0)))
        for T, c in ((294, 0), (600, 2)):
            s = 1000 * out[c][j]
            rows.append([name, E[j], T, s, out[c + 1][j], 520 * s / (s + 520)])
    rep.table(["place", "E eV", "T K", "sigma", "product", "short form"], rows,
              ["s", ".2f", "d", ".0f", ".0f", ".0f"])
    rep.line()


def maxwell(rep):
    E = np.geomspace(1e-3, 0.5, 200)
    rows = []
    for e in E:
        rows.append([e * 1000] + [e * e / (KB * T) ** 2 * math.exp(-e / (KB * T)) for T in (311.15, 373.15)])
    write_csv(DAT + "ch13-maxwell.csv", ["E", "cold", "hot"], rows)
    rep.line("Maxwell flux, most probable energy in lethargy 2 k T")
    for T in (311.15, 323.15, 373.15):
        rep.kv(f"k T at {T:.2f} K", KB * T * 1000, ".2f", "meV")
    rep.line()


def cell_term(fuel: str) -> tuple[float, float, float]:
    """(|ln p|, water share of thermal absorption, d ln k_inf / d ln rho_w).

    Two-term estimate of the lesson: less water raises f by the share of the
    thermal absorption that is in water and lowers p by |ln p|. Uniform
    thermal flux, 2200 m/s cross-sections (1/v for everything but U-235,
    whose Westcott factor at 20 C is applied), cell of the TECDOC-233 plate
    lattice, p from the Chapter 9 plate cell at 38 C."""
    c9 = load(9, "common")
    on, w, (vw, va) = c9.other_n(), c9.cell_widths(), c9.extra_vf()
    m = c9.meat_anl(fuel)
    wat, al = w[2] + w[3] * vw, w[1] + w[3] * va
    sf, sg = c9.xs("U-235", "sigma_f"), c9.xs("U-235", "sigma_g")
    s5 = c9.xs("U-235", "g_f") * sf + c9.xs("U-235", "g_g") * sg
    a = [m["N5"] * w[0] * s5, m["N8"] * w[0] * c9.xs("U-238", "sigma_g"),
         (m["NAl"] * w[0] + on["NAl_clad"] * al) * c9.xs("Al-27", "sigma_g"),
         on["NH"] * wat * c9.xs("H-1", "sigma_g")]
    share = a[3] / sum(a)
    i_eff = c9.i_eff_exact(m, 311.15)
    lnp = -math.log(c9.p_resonance(m, i_eff))
    return lnp, share, lnp - share


def size_effect(rep):
    """d ln k / d ln rho_w against the size of the core for two cells with the
    same leakage: L1^2 B^2 = 0.370 and L2^2 B^2 = 0.019 at size 1 (Ch 9)."""
    cells = {f: cell_term(f) for f in ("leu", "heu")}

    def leak(s):
        x, y = 0.370 / s ** 2, 0.019 / s ** 2
        return 2 * x / (1 + x) + y / (1 + y)

    def coef(s, f, w=1.0):
        return cells[f][2] + w * leak(s)

    def crossing(w):
        lo, hi = 1.0, 10.0
        for _ in range(60):
            mid = 0.5 * (lo + hi)
            lo, hi = (mid, hi) if coef(mid, "heu", w) > 0 else (lo, mid)
        return lo
    s = np.geomspace(0.7, 10, 120)
    write_csv(DAT + "ch13-size.csv", ["s", "leu", "heu"],
              [[x, coef(x, "leu"), coef(x, "heu")] for x in s])
    rep.line("Density coefficient of k: cell term (two-term estimate) and size")
    for f, (a, b, c) in cells.items():
        rep.kv(f"{f}: |ln p|", a, ".4f")
        rep.kv("  water share of thermal absorption", b, ".4f")
        rep.kv("  cell term d ln k_inf / d ln rho_w", c, "+.4f")
        for x in (1.0, 2.0, 4.0, 6.0):
            rep.kv(f"  with leakage, size {x:.0f}", coef(x, f), "+.3f")
    rep.kv("leakage terms at size 1: fast, thermal",
           f"{2 * 0.370 / 1.370:.2f}, {0.019 / 1.019:.2f}")
    rep.kv("heu: size at which the sign changes", crossing(1.0), ".2f")
    anl = -void.solve()[0][0][3] * 100                    # d ln k / d ln rho_w, leu core
    w = (anl - cells["leu"][2]) / leak(1.0)
    rep.kv("ANL, leu core, 38 to 50 C", anl, "+.3f")
    rep.kv("  leakage of the bare model times", w, ".2f")
    rep.kv("  heu: the sign then changes at size", crossing(w), ".2f")
    rep.line()


def plate_rise(rep):
    """Fuel node alone, water temperature fixed: 1 MW more from t = 0."""
    p = thermal_parts()
    R, tau = 1 / p["hA"], p["Cf"] / p["hA"]
    t = np.linspace(0, 0.5, 120)
    write_csv(DAT + "ch13-lump.csv", ["t", "d", "ad"],
              [[1000 * x, 1e6 * R * (1 - math.exp(-x / tau)), min(1e6 * x / p["Cf"], 1.6)] for x in t])
    rep.line("Fuel node, water at a fixed temperature, 1 MW more")
    rep.kv("final rise", 1e6 * R, ".3f", "K")
    rep.kv("initial rate", 1e6 / p["Cf"], ".2f", "K/s")
    rep.line()


def oscillation(rep):
    """One-cent reactivity oscillation: relative power, per cent, over a period."""
    k = kin()
    x = np.linspace(0, 2, 201)
    cols = [np.sin(2 * np.pi * x)]
    tab = []
    for f in (0.01, 1.0, 100.0):
        g = model.G0(2j * math.pi * f, k) * k.beta
        a, ph = abs(g), math.atan2(g.imag, g.real)
        cols.append(a * np.sin(2 * np.pi * x + ph))
        tab.append([f, a, math.degrees(ph), -ph / (2 * math.pi * f) * 1000])
    write_csv(DAT + "ch13-wiggle.csv", ["x", "rho", "a", "b", "c"], [list(v) for v in zip(x, *cols)])
    rep.line("Power oscillation for a reactivity oscillation of 1 cent")
    rep.table(["f Hz", "amplitude %", "phase deg", "lag ms"], tab, ["g", ".3f", ".2f", ".4g"])
    rep.line()


def two_lags(rep):
    """Two-lag hand model: response to a step of one cent in time."""
    def run(g, tend=60.0):
        a1, a2 = A1 * g, A2 * g

        def rhs(t, y):
            c, h1, h2 = y
            n = LAM * c + 0.01 + h1 + h2
            return [n - LAM * c, (a1 * n - h1) / T1, (a2 * n - h2) / T2]
        return solve_ivp(rhs, (0, tend), [0, 0, 0], method="Radau", rtol=1e-9,
                         atol=1e-12, dense_output=True)
    t = np.linspace(0, 60, 601)
    cols = []
    for g in (1.0, 3.0, 3.5):
        y = run(g).sol(t)
        cols.append(100 * (LAM * y[0] + 0.01 + y[1] + y[2]))
    write_csv(DAT + "ch13-lagcases.csv", ["t", "a", "b", "c"], [list(v) for v in zip(t, *cols)])
    rep.line("Two-lag model, 1 cent step: relative power change, %")
    rep.table(["t s", "g = 1", "g = 3", "g = 3.5"],
              [[x, *[float(np.interp(x, t, c)) for c in cols]] for x in (0.5, 2, 5, 10, 30, 60)],
              ["g", ".3f", ".3f", ".3f"])
    rep.kv("largest at g = 3.5, 0-30 s", float(np.max(np.abs(cols[2][t <= 30]))), ".3f", "%")
    rep.kv("largest at g = 3.5, 30-60 s", float(np.max(np.abs(cols[2][t > 30]))), ".3f", "%")
    rep.line()


def race(rep):
    """1.50 $ step from 1 W: no feedback, Doppler and water."""
    k, th, fb = kin(), thermal(), feedback()
    rho = 1.5 * k.beta
    o = solver_opts()
    o["max_step"] = 1e-3
    r = model.simulate(k, th, fb, 1.0, 0.5, rho_ext=model.step(rho), **o)
    t = np.linspace(0, 0.35, 351)
    nof = model.reference_kinetics().step_exact(rho, k, t)
    write_csv(DAT + "ch13-race.csv", ["t", "p", "nofb", "dtf", "dtc"],
              [[1000 * x, r.at("P", x) / 1e6, n / 1e6, r.at("Tf", x) - 38, r.at("Tc", x) - 38]
               for x, n in zip(t, nof)])
    tp, Pp = r.peak()
    tf, tc = r.at("Tf", tp) - 38, r.at("Tc", tp) - 38
    rep.line("1.50 $ step from 1 W")
    rep.kv("power peak", Pp / 1e6, ".1f", "MW")
    rep.kv("  time", 1000 * tp, ".1f", "ms")
    rep.kv("fuel rise at the peak", tf, ".1f", "K")
    rep.kv("water rise at the peak", tc, ".1f", "K")
    rep.kv("Doppler part at the peak", fb.af * tf / k.beta, ".3f", "$")
    rep.kv("water part at the peak", fb.ac * tc / k.beta, ".3f", "$")
    rep.kv("energy to the peak", r.at("E", tp) / 1e6, ".2f", "MJ")
    for P in (1e6, 1e7, 1e8):
        j = int(np.argmax(r.P >= P))
        rep.kv(f"time of {P/1e6:.0f} MW", 1000 * r.t[j], ".0f", "ms")
        rep.kv("  energy, fuel rise K", f"{r.E[j]/1e6:.3f} MJ, {r.Tf[j]-38:.2f}")
    rep.line()


def main():
    rep = Report()
    ten_cents(rep)
    final_state(rep)
    doppler_line(rep)
    maxwell(rep)
    size_effect(rep)
    plate_rise(rep)
    oscillation(rep)
    two_lags(rep)
    race(rep)
    rep.save("companion/ch13/expected/l_figures.txt")


if __name__ == "__main__":
    main()
