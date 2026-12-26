"""Chapter 5 lessons (v5): the small calculations that the lessons print and
that no other program of the chapter makes.

Road budget and hospital factors, one gram of F-18, the down day of the
cyclotron (three clocks), long-run averages against single years, the
common-cause estimator, Mo-99 outages, the fund for the last year, and the
reactor's bill in the decision table.
"""
from __future__ import annotations

import math

import numpy as np

from common import data, model, load
from homayoun.report import Report
import ga68_routes
import lcod_curve
import we3_mcda
import we5_lcod
import we10_staged
import we12_lost_scan


def clock(m: float) -> str:
    m = int(round(m))
    return f"{m // 60:d}:{m % 60:02d}"


def factor(t_min: float, name: str = "F-18") -> float:
    return 2.0 ** (t_min / data.half_life(name, "min"))


# [start: down_day]
def down_day():
    """Three ways the morning can go when the cyclotron does not start.

    The supplier needs one hour of beam and its own chain (A-009) to make a
    batch, or only the preparation inside the A-096 lead time if it holds
    released activity; then the road. First injection 15 min after arrival.
    """
    road = data.reg("imaging_agents.backup_transport_min")
    lead = data.reg("imaging_agents.backup_lead_time_min")    # reserve exists
    chain = data.reg("route.process_to_dispatch_min")["F-18"]
    beam = 60.0
    first = 8 * 60.0                                         # plan, Chapter 1
    need_by = first - 15.0                                   # arrival
    known = 5 * 60.0 + 10.0                                  # cyclotron silent
    made = beam + chain + road
    cases = {
        "reserve at supplier, call 5:10": known + lead,
        "made on request, call 5:10": known + made,
        "known the evening before": need_by,
    }
    return (road, lead, made, need_by - lead, need_by - made,
            {k: (arr, arr + 15.0, arr + 15.0 - first) for k, arr in cases.items()})
# [end: down_day]


def day_activity(t_arrival: float, shift: float):
    """Activity of one vial for the whole campus day (Chapter 1 schedule,
    moved by shift minutes): at arrival, at dispatch, at the supplier's EOB."""
    import we13_backup
    ch1, we2 = load(1, "model"), load(1, "we2_batches")
    n, times, a_inj, *_ = we2.solve()
    th = data.half_life("F-18", "min")
    arr = ch1.batch_need([t + shift for t in times], a_inj, t_arrival, th,
                         data.reg("fdg.syringe_eff"))
    disp = arr * factor(data.reg("imaging_agents.backup_transport_min"))
    return n, times, arr, disp, we13_backup.eob_equivalent(disp)


# [start: single_year]
def at_least(m: int, u: float, n: int = 250) -> float:
    """Chance of m or more lost days in ONE year of n independent days."""
    return 1 - sum(model.binomial_pmf(n, j, u) for j in range(m))


def single_year(u: float, n: int = 250):
    """Days lost in ONE year with hole u: mean, standard deviation, chance of
    at least one and of at least two."""
    return n * u, math.sqrt(n * u * (1 - u)), at_least(1, u, n), at_least(2, u, n)
# [end: single_year]


# [start: charged]
def charged_reactor(share: float):
    """Totals and the product-breadth flip weight when a share of the reactor's
    yearly bill is charged to the FDG doses (register: share 0)."""
    s, w, *_ = we3_mcda.solve()
    doses, lcod, bill, *_ = we5_lcod.solve()
    cost_c = lcod["B"] + share * bill / doses
    s = s.copy()
    s[2, 1] = 10.0 * lcod["A"] / cost_c
    j = data.reg("mcda.criteria").index("product_breadth")
    return (cost_c, s[2, 1], model.weighted_sum(s, w),
            model.crossover_analytic(s, w, j, 1, 2))
# [end: charged]


def main():
    r = Report()
    r.line("Road budget of F-18: T1/2 log2(F), and what is left for the road")
    proc = data.reg("route.process_to_dispatch_min")["F-18"]
    wait = data.reg("route.wait_before_injection_min")
    v = data.reg("route.road_speed_kmh")
    th = data.half_life("F-18", "min")
    r.table(["F", "budget min", "road min", "km"],
            [[f, th * math.log2(f), th * math.log2(f) - proc - wait,
              max(0.0, th * math.log2(f) - proc - wait) * v / 60]
             for f in (2, 3, 4, 5, 10)], [".0f", ".1f", ".1f", ".0f"])
    r.kv("supplier 300 km away, total min", proc + 300 / v * 60 + wait, ".0f")
    r.kv("its F", factor(proc + 300 / v * 60 + wait), ".1f")
    r.line()
    r.table(["hospital", "km/h", "min to 1st inj.", "F"],
            [[k.upper(), km / (t / 60), proc + t + 30, factor(proc + t + 30)]
             for k in "abc" for km, t, _ in [data.reg(f"hospitals.h_{k}")]],
            ["s", ".0f", ".0f", ".2f"])
    r.kv("patient of the book (B, 14:00), F", factor(240), ".2f")
    r.kv("C-11 made and used in the same house, 45 min, F", factor(45, "C-11"), ".2f")
    r.line()

    r.line("One gram of pure F-18")
    me = data.nuclear()["mass_excess"]["F-18"]["value"] / 1000.0
    a_g = model.max_specific_activity(data.half_life("F-18", "s"), model.molar_mass(18, me))
    r.kv("activity", a_g, ".3e", "Bq")
    r.kv("injections of 250 MBq in it", a_g / 250e6, ".2e")
    r.kv("mass of one injection", 250e6 / a_g * 1e12, ".0f", "pg")
    r.kv("atoms in one injection", model.atoms(250e6, data.half_life("F-18", "s")), ".3e")
    r.kv("half-life ratio Lu-177 / F-18", data.half_life("Lu-177", "s") / data.half_life("F-18", "s"), ".1f")
    r.line()

    road, lead, made, call_res, call_made, cases = down_day()
    r.line("The down day")
    r.kv("latest call, reserve at the supplier", clock(call_res))
    r.kv("latest call, batch made on request", clock(call_made))
    r.kv("minutes from call to arrival, on request", made, ".0f")
    r.table(["case", "arrival", "1st injection", "late min"],
            [[k, clock(a), clock(f), l] for k, (a, f, l) in cases.items()],
            ["s", "s", "s", ".0f"])
    n, times, arr, disp, eob = day_activity(7 * 60 + 45.0, 0.0)
    r.kv("campus patients", n, "d")
    r.kv("last injection of the plan", clock(times[-1]))
    late = cases["made on request, call 5:10"][2]
    done = sum(1 for t in times if t + late <= times[-1] + 1e-9)
    r.kv("injected by the planned end, on request", done, "d")
    r.kv("patients a year pushed past the planned end, batch on request",
         250 / (40 + 1.2) * (n - done), ".0f")
    r.kv("last injection, on request", clock(times[-1] + late))
    r.kv("activity at arrival / dispatch / supplier EOB",
         f"{arr:.2f} / {disp:.1f} / {eob:.0f} GBq")
    r.kv("failures a year; first mornings", 250 / (40 + 1.2), ".1f")
    r.kv("days lost a year by these failures", 250 * 1.2 / 41.2, ".1f")
    r.line()

    r.line("One year of 250 independent days")
    r.table(["hole", "mean days", "sd", "P(>=1)", "P(>=2)", "P(>=3)", "P(>=5)"],
            [[u, *single_year(u), at_least(3, u), at_least(5, u)] for u in (0.05, 0.03, 0.0025, 0.007025, 0.003401, 0.0020406, 0.0015)],
            [".5f", ".3f", ".2f", ".3f", ".3f", ".3f", ".3f"])
    r.kv("cyclotron + supplier: one year in ... has 2 or more",
         1 / at_least(2, 0.0020406), ".1f")
    r.line()
    n1, n2 = 18, 2
    r.kv(f"beta from {n1} single and {n2} double events", 2 * n2 / (n1 + 2 * n2), ".2f")
    r.line()

    cap = sorted(data.reg("supply_market.mo99_reactor_capacity").values(), reverse=True)
    dem = data.reg("reliability.nea_mo99_weekly_demand")
    orc = data.reg("reliability.nea_orc_margin")
    r.line("Mo-99: capacity left over demand")
    r.table(["out", "left", "over demand", "over demand + 35 %"],
            [[k, sum(cap[k:]), sum(cap[k:]) / dem, sum(cap[k:]) / dem / (1 + orc)]
             for k in (0, 1, 2)], ["d", "d", ".2f", ".2f"])
    ta = data.half_life("Mo-99", "d")
    r.kv("Mo-99 left after 1 / 6 days", f"{0.5 ** (1 / ta):.3f} / {0.5 ** (6 / ta):.3f}")
    r.kv("two weeks of stock: make at the start", 2.0 ** (14 / ta), ".0f", "x")
    tl = data.half_life("Lu-177", "d")
    r.kv("Lu-177 one week early: buy", 2.0 ** (7 / tl), ".2f", "x")
    r.line()

    r.line("Fund for 260 M in year 40")
    r.table(["rate", "PV factor", "PV M", "yearly set-aside M"],
            [[f"{x:.2f}", model.present_value(1, x, 40), model.present_value(260, x, 40),
              260 * x / ((1 + x) ** 40 - 1)] for x in (0.02, 0.04, 0.08)],
            ["s", ".4f", ".0f", ".2f"])
    r.kv("real rate for 8 % nominal, 5 % inflation", 1.08 / 1.05 - 1, ".4f")
    r.line()

    r.line("Reactor bill charged to FDG: share, cost/dose, score, totals, flip weight")
    rows = []
    for sh in (0.0, 0.01, 0.05, 0.25, 1.0):
        c, sc, t, x = charged_reactor(sh)
        rows.append([f"{sh:.2f}", c, sc, *t, x])
    r.table(["share", "C per dose", "score", "A", "B", "C", "flip"], rows,
            ["s", ".0f", ".2f", ".2f", ".2f", ".2f", ".3f"])
    r.kv("price of a saved scan, B against A, no shared cause in B", we12_lost_scan.solve()[-1], ".0f")
    r.line()

    r.line("Lesson f2: the empty years, and a wait that is worth nothing")
    fdg, _, _ = we10_staged.solve()
    r.table(["year", "doses", "buy", "make", "make dearer by M"],
            [[y, d, lcod_curve.annual_cost("A", d) / d, lcod_curve.annual_cost("B", d) / d,
              (lcod_curve.annual_cost("B", d) - lcod_curve.annual_cost("A", d)) / 1e6]
             for y, d in ((1, fdg[0]), (10, fdg[-1]))], ["d", ".0f", ".0f", ".0f", ".2f"])
    build, buy, wait, _ = lcod_curve.waiting(5000, 9000)
    r.kv("futures 5000 or 9000 doses: value of waiting", min(build, buy) - wait, ".0f")
    r.kv("half-life of money at 8 / 4 / 2 %, a", " / ".join(
        f"{math.log(2) / math.log(1 + x):.1f}" for x in (0.08, 0.04, 0.02)))
    r.line()

    r.line("Lesson g-routes, question 2: a generator twice as dear")
    _, price, c_b, _, n, nb, _, c_cyc, r_b, _ = ga68_routes.solve()
    r.kv("cost per dose; break-even doses",
         f"{2 * price / n + r_b * c_b:.0f}; {2 * price / (c_cyc - r_b * c_b):.0f}")
    r.save("companion/ch05/expected/lessons.txt")


if __name__ == "__main__":
    main()
