"""Data of the figures added in the readability rewrite, and the extra numbers
of the lessons that go with them.

  lesson_story.txt               numbers quoted in the new lesson texts
  diagrams/data/ch04-area.csv    L1   activity of 1 GBq Ga-68 and its area
  diagrams/data/ch04-starts.csv  L5   three starts, one ratio
  diagrams/data/ch04-stack.csv   L10  shares of Mo-99, Tc-99m and Tc-99
  diagrams/data/ch04-te.csv      L11  I-131 from Te-131m by two paths
  diagrams/data/ch04-modes-*.csv L12  Mo/Tc column in the plane of N1 and N2,
                                      and the arrows M N at a grid of points
  diagrams/data/ch04-need.csv    L19  Ge-68 in months and what n patients need
  diagrams/data/ch04-replace.csv L20  cost parts against the replacement time
  diagrams/data/ch04-flow.csv    L21  Rb-82 on the column under steady flow
  diagrams/data/ch04-flow-share.csv   L21  where the born Rb-82 atoms end
  diagrams/data/ch04-storage.csv L24  decay store: Lu-177 with and without Lu-177m
"""
from __future__ import annotations

import math

import numpy as np

import inputs
from inputs import data, model
from homayoun.decay import daughter_activity
from homayoun.report import Report, write_csv

lam = inputs.lam_of
MONTH = 365.25 / 12.0


def area(r):
    l2 = lam("Ga-68", "min")
    tau = 1.0 / l2
    ts = np.linspace(0.0, 480.0, 121)
    write_csv("diagrams/data/ch04-area.csv", ["t", "a"],
              [[t, math.exp(-l2 * t)] for t in ts])
    r.line("L1  same activity, different store")
    r.kv("Ga-68 mean life", tau, ".2f", "min")
    n_ga, n_ge = 1e9 * tau * 60, 1e9 / lam("Ge-68", "s")
    r.kv("atoms behind 1 GBq: Ga-68, Ge-68", f"{n_ga:.3e}, {n_ge:.3e}")
    r.kv("ratio", n_ge / n_ga, ".0f")
    r.kv("Ge-68 mean life", 1 / lam("Ge-68", "d"), ".1f", "d")
    for t in (10.0, 60.0):
        exact = (1 - math.exp(-l2 * t)) / l2
        r.kv(f"Ga-68, decays in {t:.0f} min / (A0 t)", exact / t, ".4f")


def naive(r):
    l1, l2, b = lam("Mo-99", "h"), lam("Tc-99m", "h"), inputs.b_mo_tc()
    r.line()
    r.line("L3  births x time, no leak (per unit A1(0))")
    r.kv("slope b lambda_2", b * l2, ".4f", "1/h")
    r.kv("at 24 h: line, real", f"{b * l2 * 24:.3f}, "
         f"{float(daughter_activity(1.0, l1, l2, 24.0, b=b)):.4f}")
    r.kv("at 1 h: line, real", f"{b * l2:.4f}, "
         f"{float(daughter_activity(1.0, l1, l2, 1.0, b=b)):.4f}")


def starts(r):
    l1, l2, b = lam("Mo-99", "h"), lam("Tc-99m", "h"), inputs.b_mo_tc()
    k = model.equilibrium_ratio(l1, l2, b)
    ts = np.linspace(0.0, 72.0, 145)
    rows = []
    for t in ts:
        q = math.exp(-(l2 - l1) * t)
        rows.append([t] + [k * (1 - q) + s * q for s in (0.0, 0.5, 1.6)])
    write_csv("diagrams/data/ch04-starts.csv", ["t", "r0", "r05", "r16"], rows)
    r.line()
    r.line("L5  three starts (0, 0.5, 1.6), ratio A2/A1")
    r.table(["t h", "from 0", "from 0.5", "from 1.6"],
            [row for row in rows if row[0] in (0.0, 12.0, 24.0, 48.0, 72.0)],
            [".0f", ".4f", ".4f", ".4f"])
    r.kv("K", k, ".4f")
    lag = math.log(l2 / (l2 - l1)) / l1
    r.kv("A2(t) = b A1(t - lag), lag", lag, ".2f", "h")
    r.kv("mean life of Tc-99m", 1 / l2, ".2f", "h")


def stack(r):
    l1, l2 = lam("Mo-99", "h"), lam("Tc-99m", "h")
    b, it = inputs.b_mo_tc(), inputs.br("Tc-99m", "IT")
    rows = []
    for t in np.linspace(0.0, 72.0, 145):
        n1 = math.exp(-l1 * t)
        n2 = b * l1 / (l2 - l1) * (math.exp(-l1 * t) - math.exp(-l2 * t))
        rows.append([t, n1, n1 + n2, 1.0, n2 / (1.0 - n1) if t > 0 else b])
    write_csv("diagrams/data/ch04-stack.csv", ["t", "n1", "n12", "one", "share"],
              rows)
    r.line()
    r.line("L10 share of Tc-99m among technetium atoms")
    r.table(["t h", "share", "Tc-99 per Tc-99m"],
            [[row[0], row[4], (1 - row[2]) / (row[2] - row[1])] for row in rows
             if row[0] in (6.0, 24.0, 72.0)], [".0f", ".3f", ".2f"])


def te(r):
    ls = [lam("Te-131m", "h"), lam("Te-131", "h"), lam("I-131", "h")]
    b_it, b_b = inputs.br("Te-131m", "IT"), inputs.br("Te-131m", "B-")
    c = model.bateman_coeffs(ls, [b_it, 1.0])
    rows = []
    for t in np.linspace(0.0, 240.0, 121):
        via = sum(c[2][i] * math.exp(-ls[i] * t) for i in range(3))
        direct = b_b * ls[0] / (ls[2] - ls[0]) * (math.exp(-ls[0] * t)
                                                  - math.exp(-ls[2] * t))
        rows.append([t, via, direct, via + direct, math.exp(-ls[0] * t)])
    write_csv("diagrams/data/ch04-te.csv", ["t", "via", "direct", "sum", "te"], rows)
    top = max(rows, key=lambda x: x[3])
    r.line()
    r.line("L11 I-131 atoms per initial Te-131m atom")
    r.kv("highest point (2 h grid): t, atoms", f"{top[0]:.0f} h, {top[3]:.3f}")


def modes(r):
    l1, l2, b = lam("Mo-99", "h"), lam("Tc-99m", "h"), inputs.b_mo_tc()
    v = b * l1 / (l2 - l1)
    for tag, n2 in (("a", 0.0), ("b", 0.05), ("c", 0.20)):
        pts = []
        for t in np.linspace(0.0, 240.0, 241):
            c2 = n2 - v
            pts.append([math.exp(-l1 * t),
                        v * math.exp(-l1 * t) + c2 * math.exp(-l2 * t), t])
        write_csv(f"diagrams/data/ch04-modes-{tag}.csv", ["n1", "n2", "t"], pts)
    r.line()
    r.kv("L12 slope of the slow direction N2/N1", v, ".4f")
    # arrows of equal printed length along M N (axes 1.08 by 0.215 drawn on
    # 103 mm by 55 mm); their length carries no speed
    ux, uy, size = 103.0 / 1.08, 55.0 / 0.215, 4.6          # mm per unit, mm
    rows = []
    for n1 in (0.12, 0.28, 0.44, 0.60, 0.76, 0.92):
        for n2 in (0.02, 0.05, 0.08, 0.11, 0.14, 0.17, 0.20):
            d1, d2 = -l1 * n1 * ux, (b * l1 * n1 - l2 * n2) * uy
            s = size / math.hypot(d1, d2)
            rows.append([n1, n2, s * d1 / ux, s * d2 / uy])
    write_csv("diagrams/data/ch04-modes-arrows.csv", ["x", "y", "u", "v"], rows)


def need(r):
    l1, l2 = lam("Ge-68", "d"), lam("Ga-68", "min")
    durs, y_dc, eta_post, a_inj = inputs.ga_chain()
    f = data.reg("gen_ge68.eta_el") * y_dc * math.exp(-l2 * sum(durs))
    w0 = a_inj / eta_post * math.exp(l2 * 5.0)
    g = math.exp(l2 * data.reg("ga68.injection_interval_min"))
    rows = [[m, 1850.0 * math.exp(-l1 * m * MONTH),
             3700.0 * math.exp(-l1 * m * MONTH)] for m in np.linspace(0, 24, 97)]
    write_csv("diagrams/data/ch04-need.csv", ["m", "small", "large"], rows)
    r.line()
    r.line("L18 price list at release (MBq), one batch")
    r.table(["patient", "share", "running sum"],
            [[k + 1, w0 * g ** k, w0 * (g ** (k + 1) - 1) / (g - 1)]
             for k in range(5)], ["d", ".1f", ".1f"])
    r.kv("released from a full 1.85 GBq column", 1850.0 * f
         * model.equilibrium_ratio(lam("Ge-68", "min"), l2), ".1f", "MBq")
    r.line("L19 one full-column wash must serve n patients")
    for n in (1, 2):
        nd = w0 * (g ** n - 1) / (g - 1) / f
        r.kv(f"n = {n}: needed on column, months (1.85, 3.70)",
             f"{nd:.0f} MBq, {math.log(1850 / nd) / l1 / MONTH:.1f}, "
             f"{math.log(3700 / nd) / l1 / MONTH:.1f}")


def harvest(r):
    l1, l2 = lam("Ge-68", "h"), lam("Ga-68", "h")
    eta = data.reg("gen_ge68.eta_el")
    r.line()
    r.line("L17 share of the Ga-68 atoms born in a day that is eluted")
    rows = []
    for tau in (24.0, 6.0, 4.0, 3.0, 2.0, 1.0):
        rs, _ = model.periodic_ratio(l1, l2, 1.0, eta, tau)
        rows.append([tau, eta * rs, eta * rs / (l2 * tau)])
    r.table(["interval h", "eluted / A1", "share of births"], rows,
            [".0f", ".3f", ".3f"])


def four_elutions(r):
    """The gallium day with a cap of four washes instead of three."""
    l1, l2 = lam("Ge-68", "min"), lam("Ga-68", "min")
    durs, y_dc, eta_post, a_inj = inputs.ga_chain()
    inj, grid = inputs.ga_injection_times(), inputs.elution_grid()
    r.line()
    r.line("L18 gallium day, best schedules on a 15 min grid (1.85 GBq)")
    for cap in (1, 2, 3, 4):
        served, el, _ = model.best_schedule(
            1850.0, l1, l2, data.reg("gen_ge68.eta_el"), durs, y_dc, eta_post,
            a_inj, inj, grid, max_elutions=cap)
        r.kv(f"at most {cap} washes: patients of {len(inj)}",
             f"{len(served)}  ({', '.join(inputs.clock(t) for t in el)})")
    from itertools import combinations
    n_all = 0
    ties = {1850.0: 0, 918.0: 0}
    top = {1850.0: 6, 918.0: 3}
    for combo in combinations(grid, 3):
        n_all += 1
        for a1 in ties:
            s, _ = model.plan_day(a1, l1, l2, data.reg("gen_ge68.eta_el"), durs,
                                  y_dc, eta_post, a_inj, inj, list(combo))
            ties[a1] += len(s) == top[a1]
    r.kv("three washes: timetables tried", n_all, "d")
    r.kv("of them, with 6 patients on day 1", ties[1850.0], "d")
    r.kv("with 3 patients after 9 months (918 MBq)", ties[918.0], "d")


def flow(r):
    l2 = lam("Rb-82", "min")
    k = data.reg("gen_sr82.removal_rate_per_min")
    a = model.steady_column(1.0, l2, k)
    rows = []
    for t in np.linspace(0.0, 5.0, 101):
        col = a + (1 - a) * math.exp(-(l2 + k) * t)
        out = k * (a * t + (1 - a) * (1 - math.exp(-(l2 + k) * t)) / (l2 + k))
        rows.append([t, col, out])
    write_csv("diagrams/data/ch04-flow.csv", ["t", "col", "out"], rows)
    r.line()
    r.line("L21 share of the births washed out, k/(l2 + k)")
    r.table(["k 1/min", "share out", "reaches patient (30 s)"],
            [[x, x / (x + l2), x / (x + l2) * math.exp(-l2 * 0.5)]
             for x in (0.5, 1.0, 2.0, 5.0)], [".1f", ".3f", ".3f"])
    surv = math.exp(-l2 * data.reg("gen_sr82.transit_s") / 60.0)
    rows = []
    for i, x in enumerate(data.reg("gen_sr82.removal_rate_scan_per_min")):
        share = x / (x + l2)
        rows.append([i, x, share * surv, share * (1 - surv), 1 - share])
    write_csv("diagrams/data/ch04-flow-share.csv",
              ["i", "k", "patient", "tube", "column"], rows)


def storage(r):
    lp, lm = lam("Lu-177", "d"), lam("Lu-177m", "d")
    b, rho = inputs.br("Lu-177m", "IT"), data.reg("chains04.lu177m_ratio_eob")
    amps, _ = model.fed_amplitudes(1.0, rho, lp, lm, b)
    rows = []
    for t in np.linspace(0.0, 900.0, 301):
        mix = (amps[0] * math.exp(-lp * t) + amps[1] * math.exp(-lm * t)) / (1 + rho)
        rows.append([t, max(math.exp(-lp * t), 1e-9), mix])
    write_csv("diagrams/data/ch04-storage.csv", ["t", "pure", "mix"], rows)
    r.line()
    r.line("L24 crossing of the two parts of the mixture")
    r.kv("knee: the two exponentials are equal at",
         math.log(amps[0] / amps[1]) / (lp - lm), ".0f", "d")


def replace(r):
    """Cost parts per year for the large generator, two gallium days a week:
    weekly coverage from WE 4-4, then eq-ch04-replace-cost."""
    import we12_replacement as we12
    rows = we12.yearly_parts()
    write_csv("diagrams/data/ch04-replace.csv",
              ["m", "generator", "doses", "total"], rows)
    best = min(rows, key=lambda x: x[3])
    r.line()
    r.line("L20 large generator, two days a week: thousand EUR a year")
    r.table(["months", "generators", "bought doses", "total with batches"],
            [x for x in rows if x[0] in (6, 9, 12, 13, 14, 15, 18)],
            ["d", ".1f", ".1f", ".1f"])
    r.kv("lowest total at", best[0], "d", "months")


def examples(r):
    """Extra numbers of the worked examples."""
    l1, l2 = lam("Mo-99", "h"), lam("Tc-99m", "h")
    b = inputs.b_mo_tc()
    g = lambda t: l2 / (l2 - l1) * (math.exp(-l1 * t) - math.exp(-l2 * t))
    r.line()
    r.line("E1 one reading, three feedings: MBq per 1000 MBq of Mo at the")
    r.line("last wash; first wash after 24 h gives 585, second 1 h later")
    rows = []
    for x in (0.822, b, 1.0):
        tc, eta = x * g(24.0), 0.85 * b / x
        again = (tc * (1.0 - eta) * math.exp(-l2)
                 + x * g(1.0) * math.exp(-24.0 * l1))
        rows.append([x, 1e3 * tc, eta, 1e3 * again, 1e3 * again * eta])
    r.table(["b used", "Tc at 24 h", "efficiency", "Tc 1 h later", "2nd wash"],
            rows, [".4f", ".0f", ".3f", ".0f", ".0f"])
    lr = lam("Rb-82", "min")
    k, surv = 1.0, math.exp(-lr * 0.5)
    ls = lam("Sr-82", "d")
    a = lr / (lr + k)
    out = lambda T: surv * k * (a * T + (1 - a)
                                * (1 - math.exp(-(lr + k) * T)) / (lr + k))
    need = out(1.0) / math.exp(-60.0 * ls)
    lo, hi = 1.0, 60.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if out(mid) < need else (lo, mid)
    r.line()
    r.line("E3 infusion on day 60 that gives what 1 min gave on day 0")
    r.kv("length", lo, ".1f", "min")
    r.line()
    r.line("E5 atoms 48 h after a complete wash")
    n1 = math.exp(-l1 * 48.0)
    n2 = b * l1 / (l2 - l1) * (n1 - math.exp(-l2 * 48.0))
    r.kv("N1 Mo-99", n1, ".4f")
    r.kv("N2 Tc-99m", n2, ".4f")
    r.kv("N3 Tc-99", 1 - n1 - n2, ".4f")
    r.kv("N3 / N2", (1 - n1 - n2) / n2, ".2f")
    beta, bunc, gam, gunc, target = inputs.mo99_scheme()
    none_b, none_g = [0.0] * len(bunc), [0.0] * len(gunc)
    r.line()
    r.line("E6 spread of b when only one group of data is varied (points)")
    for name, ub, ug in (("beta feedings only", bunc, none_g),
                         ("gamma intensities only", none_b, gunc),
                         ("both", bunc, gunc)):
        r.kv(name, model.feeding_mc(beta, ub, gam, ug, target, n=4000)[1],
             ".2f")
    # explicit Runge-Kutta 5(4): |R(z)| = 1 on the negative real axis
    grow = lambda z: (1 + z + z**2 / 2 + z**3 / 6 + z**4 / 24 + z**5 / 120
                      + z**6 / 600)
    lo, hi = 2.0, 5.0
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if abs(grow(-mid)) < 1 else (lo, mid)
    r.line()
    r.line("E9 explicit Runge-Kutta 5(4) on Rb-82 over 60 d")
    r.kv("stable while h * l2 is below", lo, ".2f")
    r.kv("largest step", lo / lr, ".1f", "min")
    r.kv("steps", 86400.0 * lr / lo, ".0f")
    r.kv("calls, at 6 a step, no rejected step", 6 * 86400.0 * lr / lo,
         ".0f")
    import we10_theranostic as te
    lams = [lam(n, "h") for n in ("Te-131m", "Te-131", "I-131")]
    it = inputs.br("Te-131m", "IT")
    links = [(0, 1, it), (0, 2, 1.0 - it), (1, 2, 1.0)]
    ts = np.array([0.0, 24.0, 48.0, 72.0, 90.59, 120.0])
    act = te.chain_after_eob(lams, links, 0, 24.0, ts)[2]
    r.line()
    r.line("E10 I-131 in the target, part of its maximum (full network)")
    for t, y in zip(ts, act):
        r.kv(f"{t:.0f} h after the end of irradiation", y / act[4], ".3f")
    r.line()
    r.line("E11 vials in store at one vial a week (days to 1e-5 / 7)")
    for name, days in (("pure Lu-177", 110.4), ("with Lu-177m", 742.4),
                       ("with Lu-177m, from the day of use", 1066.0)):
        r.kv(name, days / 7.0, ".0f")


def main():
    r = Report()
    r.line("Extra numbers of the rewritten lessons")
    r.line()
    for f in (area, naive, starts, stack, te, modes, need, harvest,
              four_elutions, flow, storage, replace, examples):
        f(r)
    r.save("companion/ch04/expected/lesson_story.txt")


if __name__ == "__main__":
    main()
