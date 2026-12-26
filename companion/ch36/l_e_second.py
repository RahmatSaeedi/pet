"""Lessons sec-ch36-e-dec, e-history, e-power, d-graded, f-passive: numbers
that support the hand calculations, and a SECOND route for the decay heat:
the 23 exponential groups of ANSI/ANS-5.1-1979 for thermal fission of U-235
(read by Chapter 22 in LA-7452-MS, Table XI; register decay_heat_reference)
in place of the ENDF/B-VIII.0 summation.  Shared by both routes: history,
Q per fission, U-239/Np-239, pool, rack.  Output: expected/l_e_second.txt"""
import math
import numpy as np
import common as c
from common import Report, data, m
import l_e_dec as ld

DAY = 86400.0
GRID = ld._T


# [start: solve]
def ans_groups():
    g = data.nuclear()["decay_heat_reference"]["ans79_u235"]
    return np.array(g["alpha"], float), np.array(g["lam"], float)


def ans_ratio(t, segments, R=None):
    """P/P0 with the 1979 groups; U-239/Np-239 as Chapter 22 (R captures per
    fission), last segment only (their half-lives are below 2.4 d)."""
    w, m22 = c.ch22(), c.ch22_model()
    al, lam = ans_groups()
    p1, p2 = m22.u239_np239_power(
        t, segments[-1][0], w.R if R is None else R, w.net.lam[w.iu],
        w.net.lam[w.inp], w.net.e_tot[w.iu], w.net.e_tot[w.inp], w.Q)
    return m22.exp_history(t, segments, al, lam, w.Q) + p1 + p2


def cumulative(r):
    return np.concatenate(([0.0], np.cumsum(0.5 * (r[1:] + r[:-1])
                                            * np.diff(GRID)))) * c.P_NOM


def ans_times():
    """Days from 38 to 100 C with the 1979 groups: equilibrium core, same
    with the rack."""
    c22 = ld.load_ch22_common()
    n = int(c22.ch22("storage")["cycles_in_core"])
    t = np.maximum(GRID, 1e-3)
    r = sum(ans_ratio(t, c22.cycle_segments(k)) for k in range(1, n + 1)) / n
    E, need = cumulative(r), ld.heat_needed(ld.pool())
    return (float(np.interp(need, E, GRID)) / DAY,
            float(np.interp(need, E + ld.rack_power() * GRID, GRID)) / DAY)


def park_with_ans(R):
    """First stage of Park et al. (27.3 m3, 50 to 100 C, factor 1.2) with the
    1979 groups after endless operation and R captures per fission, in h."""
    p = c.a36("kns2013")
    c22 = ld.load_ch22_common()
    E1 = p["S1_m3"] * c22.water(50.0, "rho") * c22.water(75.0, "cp") * 50.0
    k = p["power_MW"] * 1e6 * p["factor"] / c.P_NOM
    E = cumulative(ans_ratio(np.maximum(GRID, 1e-3),
                             [(c.ch22_model().T_INF, 1.0)], R)) * k
    return float(np.interp(E1, E, GRID)) / 3600.0


def group_gain(tau_a=1.0):
    """Mean over 1..10 cycles of the content of a group with mean life tau_a
    years, relative to one cycle."""
    c22 = ld.load_ch22_common()
    cy = c22.cycle()
    r = math.exp(-(cy["fpd"] + cy["outage_d"]) / (tau_a * 365.25))
    n = int(c22.ch22("storage")["cycles_in_core"])
    return r, sum((1 - r ** k) / (1 - r) for k in range(1, n + 1)) / n


def hot_pool_factor(T):
    """Laminar loop: W^2 = P beta rho^2 / (cp mu) x const. Ratio of W at the
    same heat, water at T against the mean water of Chapter 22's day row."""
    c22 = ld.load_ch22_common()

    def f(x):
        return c22.beta_water(x) * c22.water(x, "rho") ** 2 / (
            c22.water(x, "cp") * c22.water(x, "mu"))
    return math.sqrt(f(T) / f(38.0 + 7.74 / 2))
# [end: solve]


def main():
    r = Report()
    d, M, Eh, Et, zb, t1 = ld.grace()
    rack = ld.rack_power()
    A = d["rho_b"] * d["A"] * d["hfg"]                       # J per metre

    def P(day, k, rk=False):
        return float(ld.core_ratio(day * DAY, k)[0]) * c.P_NOM + (rack if rk else 0)
    r.line("hand route from day 30: days = (energy missing) / (power at day 30)")
    rows = []
    for lab, k, rk in (("one cycle", "one", False), ("equilibrium", "eq", False),
                       ("eq. + rack", "eq", True)):
        E30 = ld.energy_at(30 * DAY, k, rk)
        tx = ld.time_for_energy(Eh, k, rk) / DAY
        rows.append([lab, E30 / 1e9, (Eh - E30) / 1e9, P(30, k, rk) / 1e3,
                     (Eh - E30) / P(30, k, rk) / DAY, tx, P(tx, k, rk) / 1e3,
                     1e9 / P(tx, k, rk) / DAY])
    r.table(["core", "E30 GJ", "missing", "P30 kW", "days", "t100 d", "P(t100)",
             "d per GJ"], rows, ["", ".2f", ".2f", ".2f", ".1f", ".1f", ".2f", ".1f"])
    rr, g = group_gain()
    r.kv("group of 1 a mean life: r per cycle, gain", f"{rr:.3f}, {g:.2f}")
    r.kv("Cs-137, eq. core over one cycle", group_gain(30.08 / math.log(2))[1], ".2f")
    r.line()
    r.line("second route: ANS-5.1-1979 U-235 groups, same history and pool")
    a, b = ans_times()
    e1, e2 = (ld.time_for_energy(Eh, "eq", x) / DAY for x in (False, True))
    r.kv("equilibrium core: ANS, this book", f"{a:.1f}, {e1:.1f}", "", "d")
    r.kv("with the rack: ANS, this book", f"{b:.1f}, {e2:.1f}", "", "d")
    for R in (0.128, 0.25, 0.36, 0.40, 0.60):
        r.kv(f"Park et al. stage 1, endless operation, R = {R:g}",
             park_with_ans(R), ".1f", "h")
    r.line()
    r.kv("eq. + rack with 13 % more core heat", float(np.interp(
        Eh, 1.13 * ld.energy_curve("eq") + rack * GRID, GRID)) / DAY, ".1f", "d")
    r.line("with the loss 0.8 kW/K: power at the hottest moment")
    UA, Tm, tm = ld.with_loss("eq", True)
    r.kv("  day, core kW, all kW, loss kW", f"{tm / DAY:.1f}, {P(tm / DAY, 'eq') / 1e3:.1f}, "
         f"{P(tm / DAY, 'eq', True) / 1e3:.1f}, {UA * (Tm - d['T0']) / 1e3:.1f}")
    r.line()
    r.line("after 100 C (eq. core + rack)")
    p100 = P(e2, "eq", True)
    r.kv("power, level fall per day", f"{p100 / 1e3:.1f} kW, {100 * p100 * DAY / A:.1f} cm/d")
    r.kv("level 1 m lower on day", ld.time_for_energy(Eh + A, "eq", True) / DAY, ".0f", "d")
    r.kv("level at the core top, no loss, rack constant",
         ld.time_for_energy(Eh + d["above_core"] * A, "eq", True) / DAY, ".0f", "d")
    r.kv("energy for that", (Eh + d["above_core"] * A) / 1e9, ".0f", "GJ")
    r.kv("if all heat had evaporated water: fall at that day", Eh / A, ".2f", "m")
    r.kv("one metre of boiling pool", A / 1e9, ".1f", "GJ")
    r.line()
    W = c.a36("small_pool")["water_t"] * 1e3
    r.kv("100 kW core, one cycle, all heat to 1e8 s", Et / 100 / 1e9, ".2f", "GJ")
    r.kv("  rise of a 20 t pool", Et / 100 / (W * 4.18e3), ".1f", "K")
    r.kv("whole core index at 1 m, 1 d (element / share)", c.text_number(
        32, "l_g_spent.txt", "1 d", 4) / c.text_number(
        32, "l_g_spent.txt", "one element's power share"), ".3g", "Gy/h")
    r.kv("  over the hot cell", c.text_number(32, "l_g_spent.txt", "1 d", 4)
         / c.text_number(32, "l_g_spent.txt", "one element's power share")
         / c.hv(32, "hotcell.peak_kerma_yardstick.teaching_week"), ".2e")
    r.line()
    f = hot_pool_factor(100.0)
    p1 = 32.1
    dT = 7.74 * math.sqrt((p100 - rack) / 1e3 / p1) / f
    r.kv("natural circulation, water at 100 against 42 C: flow x", f, ".2f")
    r.kv("  core rise at that day, hot pool", dT, ".1f", "K")
    r.kv("  same heat, pool at 38 C", dT * f, ".1f", "K")
    sat = data.reg("water22.nist_saturation")
    r.kv("sqrt law from 1 h to 1 d: factor, W, rise",
         f"{math.sqrt(32.1 / 111.0):.3f}, {1.875 * math.sqrt(32.1 / 111):.2f}, "
         f"{14.17 * math.sqrt(32.1 / 111):.1f}")
    r.kv("sqrt law at 60 kW from 1 h: W, rise",
         f"{1.875 * math.sqrt(60 / 111):.2f}, {14.17 * math.sqrt(60 / 111):.1f}")
    r.line()
    ps = c.a36("spurious_trip")["p_channel"]
    r.kv("spurious trip: 1oo2, 2oo3", f"{1 - (1 - ps) ** 2:.4f}, "
         f"{3 * ps ** 2 * (1 - ps) + ps ** 3:.1e}")
    L = c.a36("facility_life")["years"]
    r.kv("expected number in the life: f = 0.1, 1e-4", f"{0.1 * L:g}, {1e-4 * L:g}")
    for q in (0.001, 0.005, 0.01):
        u, be = 0.01, 0.1
        two = ((1 - be) * u + q) ** 2 + be * u
        one = m.one_oo_two_unavail(u + q, be)
        r.kv(f"valves, q = {q:g}: two crews, one crew, ratio",
             f"{two:.3e}, {one:.3e}, {one / two:.2f}")
    r.save(c.out("l_e_second"))


if __name__ == "__main__":
    main()
