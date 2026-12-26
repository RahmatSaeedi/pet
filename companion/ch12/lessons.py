"""Chapter 12 lesson checks (v4): hand calculations of the lessons, one
output file per lesson (companion/ch12/expected/lesson_*.txt).

    python companion/ch12/lessons.py
"""
from __future__ import annotations

import math

import numpy as np

from common import Lam_hrr, beta_eff, ch08_thermal_sigma_a, data, hrr, model, spec
from homayoun.report import Report, write_csv

OUT = "companion/ch12/expected/"


# ------------------------------------------------------------ b-physics
def precursor():
    T = data.half_life("Br-87")
    lam = math.log(2.0) / T
    times = data.reg("ch12.lesson_precursor_times_s")
    left = [(t, math.exp(-lam * t)) for t in times]
    t99 = math.log(100.0) / lam
    return T, lam, 1.0 / lam, left, t99


def out_precursor():
    T, lam, tau, left, t99 = precursor()
    r = Report()
    r.line("One precursor, Br-87 (ENSDF via LiveChart)")
    r.kv("half-life", T, ".2f", "s")
    r.kv("lambda = ln 2 / T1/2", lam, ".5f", "1/s")
    r.kv("mean life 1/lambda", tau, ".2f", "s")
    for t, f in left:
        r.kv(f"emission left after {t:.0f} s", f, ".4f")
    r.kv("time to 99 % of equilibrium", t99, ".1f", "s")
    r.save(OUT + "lesson_precursor.txt")


PAIRS = (("Br-87", "Kr-87", "Kr-86"), ("I-137", "Xe-137", "Xe-136"))


def qwindow():
    """Q(beta-) of the precursor, S_n of the daughter and the energy window
    Q_bn = Q_b - S_n shared by the neutron and the recoil (AME2020, MeV)."""
    me = data.mass_excess
    rows = []
    for p, d, g in PAIRS:
        qb = me(p) - me(d)
        sn = me(g) + me("n") - me(d)
        A = int(g.split("-")[1])
        rows.append((p, qb, sn, qb - sn, (qb - sn) * A / (A + 1)))
    return rows


def out_qwindow():
    r = Report()
    r.line("Beta-delayed neutron emission: energy window (AME2020 masses)")
    r.table(["precursor", "Q_b MeV", "S_n MeV", "Q_b - S_n", "max E_n MeV"],
            qwindow(), ["s", ".4f", ".4f", ".4f", ".4f"])
    r.line("max E_n: neutron share of the window (recoil takes 1/(A+1))")
    r.save(OUT + "lesson_qwindow.txt")


# ------------------------------------------------------------ c-lifetime
def lifetime():
    v0 = float(data.nuclear()["neutron_xs"]["conventions"]["v0_m_per_s"]["value"]) * 100.0
    T0 = float(data.nuclear()["neutron_xs"]["conventions"]["T0_K"]["value"])
    T = float(data.reg("hrr.water_temperature_benchmark")) + 273.15
    vbar = 2.0 / math.sqrt(math.pi) * v0 * math.sqrt(T / T0)      # cm/s
    # speed and cross section must be averages over ONE spectrum (D-902):
    # both are Maxwellian here. EIR's 0.1241 is an average over another, harder
    # thermal spectrum and is printed only to show that it does not belong here.
    Sa2 = ch08_thermal_sigma_a()
    D1, D2, Sa1, Sa2_eir, nSf1, nSf2, S12, kinf = data.reg("hrr_xs2g.fuel_leu_bu0")
    B2 = float(data.reg("hrr.anl_buckling_cm2"))
    l_inf = 1.0 / (vbar * Sa2)                       # thermal, infinite cell
    l_leak = 1.0 / (vbar * (Sa2 + D2 * B2))          # thermal, with leakage
    P_tnl = Sa2 / (Sa2 + D2 * B2)
    return dict(v0=v0, vbar=vbar, Sa2=Sa2, D2=D2, B2=B2, l_inf=l_inf,
                l_leak=l_leak, P_tnl=P_tnl, Lam=Lam_hrr(), kinf=kinf,
                Sa2_eir=Sa2_eir, Lam_cell=l_inf / kinf,
                Lam_heu=spec("generation_time_heu") * 1e-6)


def out_lifetime():
    d = lifetime()
    r = Report()
    r.line("Thermal-neutron lifetime in the fresh LEU cell, one Maxwellian spectrum")
    r.kv("v0 (2200 m/s convention)", d["v0"], ".4g", "cm/s")
    r.kv("v-bar, Maxwellian at 20 C", d["vbar"], ".4g", "cm/s")
    r.kv("Sigma_a2 (Ch 8, same Maxwellian)", d["Sa2"], ".4f", "1/cm")
    r.kv("absorption rate v Sa2 per neutron", d["vbar"] * d["Sa2"], ".0f", "1/s")
    r.kv("l_th infinite cell 1/(v Sa2)", d["l_inf"] * 1e6, ".2f", "us")
    r.kv("D2 (EIR)", d["D2"], ".4f", "cm")
    r.kv("Sa2 + D2 B^2", d["Sa2"] + d["D2"] * d["B2"], ".4f", "1/cm")
    r.kv("thermal non-leakage (ANL B^2)", d["P_tnl"], ".4f")
    r.kv("l_th with leakage", d["l_leak"] * 1e6, ".2f", "us")
    r.kv("k-infinity of the cell (EIR)", d["kinf"], ".4f")
    r.kv("generation time of the cell l/k", d["Lam_cell"] * 1e6, ".1f", "us")
    r.kv("ANL generation time, LEU", d["Lam"] * 1e6, ".2f", "us")
    r.kv("ANL generation time, HEU", d["Lam_heu"] * 1e6, ".2f", "us")
    r.kv("generation time, ANL core / fresh cell", d["Lam"] / d["Lam_cell"], ".2f")
    r.save(OUT + "lesson_lifetime.txt")


# ------------------------------------------------------------ d-point
def point():
    k = hrr()
    rows = []
    for dol in (0.0, 0.1, 0.5):
        rho = dol * beta_eff()
        a = (rho - k.beta) / k.Lam
        rows.append((dol, a, -1e3 / a))
    c_eq = k.b / k.l                       # c_i = Lambda C_i / n at critical
    return k, rows, c_eq, float(c_eq.sum()) / k.Lam


def out_point():
    k, rows, c_eq, stored = point()
    r = Report()
    r.line("Point kinetics, HRR: coefficient of n in dn/dt (prompt part)")
    r.table(["rho $", "(rho-beta)/Lam 1/s", "time const ms"], rows,
            [".1f", ".2f", ".3f"])
    r.line()
    r.line("critical equilibrium: c_i = beta_i/lambda_i (seconds of power)")
    r.line("  " + "  ".join(f"{x:.5f}" for x in c_eq))
    r.kv("sum c_i (s)", float(c_eq.sum()), ".5f")
    r.kv("precursors per neutron sum C_i/n", stored, ".0f")
    r.save(OUT + "lesson_point.txt")


# ------------------------------------------------------------ e-roots, e-step
def onegroup():
    k6 = hrr()
    lam = model.one_group_lambda(k6)
    rows, steps = [], []
    for dol in (0.1, 0.5, 0.8, 0.9):
        rho = dol * beta_eff()
        w1, w2, A1, A2 = model.one_group_amplitudes(rho, k6.beta, lam, k6.Lam)
        a1, a2 = model.one_group_approx_roots(rho, k6.beta, lam, k6.Lam)
        rows.append((dol, w1, a1, w2, a2, A1, A2))
        jb = k6.beta / (k6.beta - rho)
        for t in (0.0, 0.05, 1.0, 10.0):
            n1 = A1 * math.exp(w1 * t) + A2 * math.exp(w2 * t)
            napp = jb * math.exp(a1 * t) - rho / (k6.beta - rho) * math.exp(a2 * t)
            n6 = float(model.step_exact(rho, k6, [t])[0])
            steps.append((dol, t, n1, napp, n6))
    return lam, rows, steps


def out_onegroup():
    lam, rows, steps = onegroup()
    r = Report()
    r.line(f"One delayed group (lambda-bar = {lam:.5f} 1/s), HRR beta and Lambda")
    r.table(["rho $", "w1", "w1 approx", "w2", "w2 approx", "A1", "A2"], rows,
            [".1f", ".5g", ".5g", ".5g", ".5g", ".5f", ".5f"])
    r.line()
    r.table(["rho $", "t s", "n 1-group", "n approx", "n 6-group"], steps,
            [".1f", ".2f", ".5g", ".5g", ".5g"])
    r.save(OUT + "lesson_onegroup_roots.txt")
    # plot data: the two exponentials of the 0.5 $ step and their sum
    rho = 0.5 * beta_eff()
    k6 = hrr()
    w1, w2, A1, A2 = model.one_group_amplitudes(rho, k6.beta, lam, k6.Lam)
    t = np.concatenate([np.linspace(0, 0.1, 51), np.linspace(0.12, 3.0, 145)])
    write_csv("diagrams/data/ch12-onegroup.csv", ["t", "slow", "fast", "sum"],
              [(ti, A1 * math.exp(w1 * ti), A2 * math.exp(w2 * ti),
                A1 * math.exp(w1 * ti) + A2 * math.exp(w2 * ti)) for ti in t])


# ------------------------------------------------------------ h-ramp
def ramp():
    k6 = hrr()
    lam = model.one_group_lambda(k6)
    p = data.reg("ch12.ramp_lesson")
    a = p["rate_dollar_s"] * beta_eff()
    times = p["times_s"]
    closed = model.pja_ramp_one_group(a, k6.beta, lam, times)
    k1 = model.make_set("1g", [k6.beta], [lam], k6.Lam)
    s1 = model.solve(model.ramp(a), k1, max(times), t_eval=times, rtol=1e-10)
    s6 = model.solve(model.ramp(a), k6, max(times), t_eval=times, rtol=1e-10)
    return a, lam, list(zip(times, closed, s1.n, s6.n))


def out_ramp():
    a, lam, rows = ramp()
    r = Report()
    r.line("Ramp 0.1 $/s from critical: one-group PJA closed form vs ODEs")
    r.kv("a = rate x beta", a, ".4e", "1/s")
    r.kv("exponent (lam beta + a)/a", (lam * beta_eff() + a) / a, ".4f")
    r.table(["t s", "closed form", "1-group ODE", "6-group ODE"], rows,
            [".0f", ".5g", ".5g", ".5g"])
    r.save(OUT + "lesson_ramp.txt")


# ------------------------------------------------------------ i-approach
def approach():
    k6 = hrr()
    rows = []
    for kk in data.reg("ch12.approach_k"):
        rho = (kk - 1.0) / kk
        M = 1.0 / (1.0 - kk)
        w1 = model.inhour_roots(rho, k6)[0]
        rows.append((kk, rho * 1e5, rho / beta_eff(), M, 1.0 / M, -1.0 / w1))
    return rows


def equal_steps():
    """Five states with equal steps of k: the level and its inverse."""
    return [(i + 1, 1.0 / (1.0 - kk), 1.0 - kk)
            for i, kk in enumerate(data.reg("ch12.approach_equal_k"))]


def out_approach():
    rows = approach()
    r = Report()
    r.line("Subcritical states: multiplication and the slowest decay (HRR)")
    r.table(["k", "rho pcm", "rho $", "M = 1/(1-k)", "1/M", "-1/w1 s"], rows,
            [".3f", ".1f", ".3f", ".5g", ".4f", ".1f"])
    r.line("-1/w1: e-folding time of the slowest mode after a small change")
    r.line()
    r.line("Five calculated states with equal steps of k (the puzzle of the lesson)")
    r.table(["state", "M", "1/M"], equal_steps(), ["d", ".1f", ".2f"])
    r.save(OUT + "lesson_approach.txt")
    write_csv("diagrams/data/ch12-approach.csv", ["k", "invM", "tau"],
              [(x[0], x[4], x[5]) for x in rows])
    k6 = hrr()
    write_csv("diagrams/data/ch12-approach5.csv", ["k", "M", "invM", "tau"],
              [(kk, 1.0 / (1.0 - kk), 1.0 - kk,
                -1.0 / model.inhour_roots((kk - 1.0) / kk, k6)[0])
               for kk in data.reg("ch12.approach_equal_k")])


if __name__ == "__main__":
    out_precursor()
    out_qwindow()
    out_lifetime()
    out_point()
    out_onegroup()
    out_ramp()
    out_approach()
