"""Lesson g-schedule / WE 25-7: a weekly multi-target plan chosen by
enumeration. Output: expected/l_g_sched.txt
"""
from __future__ import annotations

import itertools
import math

import common as c
from common import Report, m, data

PRODUCTS = ["lu", "i131", "cu", "mo"]
NAMES = {"lu": "Lu-177", "i131": "I-131", "cu": "Cu-64", "mo": "Mo-99"}


# [start: solve]
def unit_activity(prod, position, T_d):
    """GBq at delivery of ONE target unit irradiated T_d days."""
    s = data.reg("ch25.schedule")
    T = T_d * c.DAY
    if prod == "lu":
        sc = c.lu_direct(position)
        sc["mass_mg"] = s["unit_lu_mg"]
        a = c.lu_atoms(sc)
        n = c.lu_network(sc).advance([a["n175"], a["n176"], 0, 0], T, True)
        n = c.lu_network(sc).advance(n, s["deliv_lu_h"] * c.HOUR, False)
        return n[2] * sc["lam177"] / 1e9
    if prod == "i131":
        sc = c.te_scenario(position)
        sc["teo2_g"] = s["unit_te_g"]
        n = c.te_network(sc).advance([c.te_atoms(sc), 0, 0, 0], T, True)
        n = c.te_network(sc).advance(n, s["deliv_i_h"] * c.HOUR, False)
        return n[3] * sc["lam_i"] / 1e9
    if prod == "cu":
        cu = c.cu_scenario(position)
        n63 = (s["unit_cu_mg"] * 1e-3 * c.NA / m.element_weight("Cu")
               * data.abundance("Cu-63"))
        n = float(m.two_step(n63, cu["r63"], cu["r63"], cu["lam64"], T))
        dt = s["deliv_cu_h"] * c.HOUR
        return n * cu["lam64"] * math.exp(-cu["lam64"] * dt) / 1e9
    r98 = c.r_ng("Mo-98", position)
    n98 = (s["unit_mo_g"] * c.NA / m.element_weight("Mo")
           * data.abundance("Mo-98"))
    lam = m.lam("Mo-99")
    n = float(m.two_step(n98, r98, r98, lam, T))
    return n * lam * math.exp(-lam * s["deliv_mo_h"] * c.HOUR) / 1e9


def plan_cost(choice, demand, tau, cache):
    """choice: {prod: (position, T_d)}.
    Returns (units, trap slot-d, core slot-d)."""
    units, used = 0, {"trap": 0.0, "core": 0.0}
    for prod, (pos, T) in choice.items():
        a = cache[(prod, pos, T)]
        k = math.ceil(demand[prod] / a - 1e-12)
        units += k
        used[pos] += k * (T + tau)
    return units, used["trap"], used["core"]
# [end: solve]


def main():
    s = data.reg("ch25.schedule")
    tau = float(data.reg("ch25.delivery")["turnaround_d"])
    demand = {"lu": s["demand_lu_GBq"], "i131": s["demand_i131_GBq"],
              "cu": s["demand_cu_GBq"], "mo": s["demand_mo_GBq"]}
    cap = {"trap": s["slots_trap"] * s["week_d"], "core": s["slots_core"] * s["week_d"]}
    days = [1, 2, 3, 4, 5, 6, 7]
    cache = {(p, pos, T): unit_activity(p, pos, T)
             for p in PRODUCTS for pos in ("trap", "core") for T in days}
    r = Report()
    u = data.reg("ch25.schedule")
    r.line("GBq at delivery from ONE unit; unit masses (element, TeO2 for Te):")
    r.line(f"Lu {u['unit_lu_mg']:g} mg, Te {u['unit_te_g']:g} g, "
           f"Cu {u['unit_cu_mg']:g} mg, Mo {u['unit_mo_g']:g} g")
    rows = []
    for p in PRODUCTS:
        for pos in ("trap", "core"):
            rows.append([NAMES[p], pos] + [cache[(p, pos, T)] for T in (1, 3, 5, 7)])
    r.table(["product", "position", "1 d", "3 d", "5 d", "7 d"], rows,
            ["s", "s", ".4g", ".4g", ".4g", ".4g"])
    r.line()
    r.line("Weekly demand at delivery, GBq: " + ", ".join(
        f"{NAMES[p]} {demand[p]:.0f}" for p in PRODUCTS))
    r.line(f"capacity (slot-days): trap {cap['trap']:.0f}, core {cap['core']:.0f};"
           f" turnaround {tau:.0f} d per unit")
    r.line()
    options = [(pos, T) for pos in ("trap", "core") for T in days]
    best, best2, feasible = None, None, 0
    for combo in itertools.product(options, repeat=len(PRODUCTS)):
        choice = dict(zip(PRODUCTS, combo))
        units, ut, uc = plan_cost(choice, demand, tau, cache)
        if ut <= cap["trap"] and uc <= cap["core"]:
            feasible += 1
            for slot, key in (("a", (units, ut + uc)), ("b", (ut, units))):
                cur = best if slot == "a" else best2
                if cur is None or key < cur[0]:
                    new = (key, choice, units, ut, uc)
                    if slot == "a":
                        best = new
                    else:
                        best2 = new
    r.kv("combinations examined", len(options) ** len(PRODUCTS), "d")
    r.kv("feasible combinations", feasible, "d")
    for title, plan in (("fewest target units, then fewest slot-days", best),
                        ("fewest TRAP slot-days, then fewest units", best2)):
        r.line()
        if plan is None:
            r.line("no feasible plan: the demand exceeds the capacity")
            continue
        _, choice, units, ut, uc = plan
        r.line("Plan: " + title)
        rows = []
        for p in PRODUCTS:
            pos, T = choice[p]
            a = cache[(p, pos, T)]
            k = math.ceil(demand[p] / a - 1e-12)
            rows.append([NAMES[p], pos, T, k, a, k * a, k * (T + tau)])
        r.table(["product", "position", "T d", "units", "GBq/unit",
                 "GBq total", "slot-d"], rows,
                ["s", "s", ".0f", ".0f", ".4g", ".4g", ".1f"])
        r.kv("total units", units, "d")
        r.kv("trap slot-days used of capacity", ut, ".1f")
        r.kv("core slot-days used of capacity", uc, ".1f")
    # naive plan: everything 7 d in the trap
    naive = {p: ("trap", 7) for p in PRODUCTS}
    u, ut, uc = plan_cost(naive, demand, tau, cache)
    r.line()
    r.kv("naive: all 7 d in the trap: units", u, "d")
    r.kv("naive: trap slot-days needed", ut, ".1f")
    r.kv("naive feasible", int(ut <= cap["trap"]), "d")
    r.save("companion/ch25/expected/l_g_sched.txt")


if __name__ == "__main__":
    main()
