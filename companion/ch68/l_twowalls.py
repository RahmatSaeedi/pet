r"""Puzzle and answer of Chapter 68: two walls and one money table after thirty years of waiting."""
import math

import common as c
import inventory as inv
import model as m
import plan

W = c.A("waiting")
T, R = float(W["wait_a"]), float(W["r_base"])
LCO, LEU = c.lam_a("Co-60"), math.log(2.0) / c.EU_HALF_A
F0 = inv.concrete_face(plan.CON["base_gap_cm"], plan.CON["kappa_th_over_fast"])
CO, EU = F0["Co-60"], F0["Eu-152"]
CO59 = c.ho(59, "concrete.ordinary.co60_surface_Bq_g")
EU59 = c.ho(59, "concrete.ordinary.eu152_surface_Bq_g")
L59 = plan.CONC_RELAX["ch59"]
L68 = plan.CONC_RELAX["base"]
S = plan.COST["surveillance_per_year"]


def index(co, eu, t):
    """Sum of ratios to the invented reference (1 Bq/g for both) after t years."""
    return co * math.exp(-LCO * t) + eu * math.exp(-LEU * t)


def depth(co, eu, relax, t):
    s = index(co, eu, t)
    return relax * math.log(s) if s > 1.0 else 0.0


def zero_year(co, eu):
    lo, hi = 0.0, 5000.0
    if index(co, eu, 0.0) <= 1.0:
        return 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if index(co, eu, mid) > 1.0 else (lo, mid)
    return hi


def annuity(r, t):
    return t if r == 0.0 else (1.0 - (1.0 + r) ** -t) / r


def bill(w, s, r, t):
    """Money needed today for: work w (relative to today's work) after t years, guard s per year until then."""
    return w * (1.0 + r) ** -t + s * annuity(r, t)


W_CLASS = plan.strategy_cost(T)["work"] / plan.strategy_cost(0.0)["work"]
W_SMOOTH = plan.smooth_work(plan.streams(T)) / plan.smooth_work(plan.streams(0.0))
W_MAIN = W_SMOOTH                                    # the form without classes is the main one since 2026-12-24
END59 = 3.9                                          # upper edge of the flux of Chapter 59 over its base


def equal_rate(w, s, t):
    """Rate at which interest alone (w = 1) gives the same bill as decay alone (r = 0)."""
    lo, hi = 0.0, 1.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if bill(1.0, s, mid, t) > w + s * t else (lo, mid)
    return hi


if __name__ == "__main__":
    r = c.Report()
    r.line("Puzzle: two walls, the same waiting")
    r.kv("waiting time", T, ".0f", "a")
    r.kv("cobalt-60 falls by", 1 / math.exp(-LCO * T), ".2f")
    r.kv("europium-152 falls by", 1 / math.exp(-LEU * T), ".2f")
    r.line()
    rows = []
    for t in (0, 5, 10, 20, 30, 40, 60, 100, 150):
        rows.append([t, index(CO, EU, t), depth(CO, EU, L68, t), depth(CO, EU, L68, t) / depth(CO, EU, L68, 0),
                     index(CO59, EU59, t), depth(CO59, EU59, L59, t)])
    r.table(["a", "S pool", "cm pool", "share", "S cycl", "cm cycl"], rows, [".0f", ".4g", ".2f", ".4f", ".4g", ".2f"])
    r.kv("pool wall: year of zero depth", zero_year(CO, EU), ".1f", "a")
    r.kv("cyclotron wall: year of zero depth", zero_year(CO59, EU59), ".2f", "a")
    r.kv("cm per year, europium alone, pool", L68 * LEU, ".3f", "cm/a")
    r.kv("cm per year, europium alone, cyclotron", L59 * LEU, ".3f", "cm/a")
    r.line()
    r.line("depth against the ratio slow/fast at the face; the reference is 1 Bq/g")
    rows = []
    for k in plan.CON["kappa_sweep"]:
        f = inv.concrete_face(plan.CON["base_gap_cm"], k)
        d0, d1 = depth(f["Co-60"], f["Eu-152"], L68, 0), depth(f["Co-60"], f["Eu-152"], L68, T)
        a, b = plan.streams(0.0, kappa=k), plan.streams(T, kappa=k)
        w1, w2 = plan.smooth_work(b) / plan.smooth_work(a), plan.strategy_cost(T, kappa=k)["work"] / plan.strategy_cost(0.0, kappa=k)["work"]
        rows.append([k, index(f["Co-60"], f["Eu-152"], 0), d0, d1, d1 / d0, L59 / L68 * d0, w1, w2, a[-1]["class"] + b[-1]["class"]])
    r.table(["ratio", "S0", "cm", "cm 30 a", "share", "cm L=15", "w smooth", "w class", "class"], rows, [".2f", ".4g", ".1f", ".1f", ".3f", ".1f", ".3f", ".3f", "s"])
    r.line()
    r.line("Money needed, per cent of the cost of dismantling on the day of the end")
    rows = []
    for nm, w in (("smooth", W_SMOOTH), ("classes", W_CLASS)):
        for rt in (0.0, 0.02, 0.03, R, 0.07):
            rows.append([nm, rt, 100 * w * (1 + rt) ** -T, 100 * S * annuity(rt, T), 100 * bill(w, S, rt, T), 100 * bill(1.0, S, rt, T), 100 * bill(w, S, 0.0, T)])
    r.table(["form", "rate", "dism", "care", "both", "stone", "decay only"], rows, ["s", ".2f"] + [".1f"] * 5)
    v = (1 + R) ** -T
    r.line("steps from 100: decay, then interest on it, then care")
    r.line(f"  smooth: 100 > {100 * W_SMOOTH:.1f} > {100 * W_SMOOTH * v:.1f} > {100 * bill(W_SMOOTH, S, R, T):.1f}")
    r.line(f"  stone:  100 > 100 > {100 * v:.1f} > {100 * bill(1.0, S, R, T):.1f}")
    r.kv("cost after waiting over cost at the end, smooth", W_SMOOTH, ".4f")
    r.kv("cost after waiting over cost at the end, classes", W_CLASS, ".4f")
    r.kv("exponent of hours, of disposal", f"{plan.EXP_H:.4f}, {plan.EXP_D:.4f}")
    r.kv("  S ten times larger: hours, disposal times", f"{10 ** plan.EXP_H:.2f}, {10 ** plan.EXP_D:.2f}")
    r.line("classes with another middle boundary instead of 100:")
    old = list(plan.DEC)
    for bd in (50.0, 100.0, 500.0, 1000.0, 2000.0):
        plan.DEC[1] = bd
        r.kv(f"  boundary {bd:g}: cost over cost at the end", plan.strategy_cost(T)["work"] / plan.strategy_cost(0.0)["work"], ".3f")
    plan.DEC[:] = old
    r.kv("rate where interest alone equals decay alone, smooth", equal_rate(W_SMOOTH, S, T), ".4f")
    r.kv("rate where interest alone equals decay alone, classes", equal_rate(W_CLASS, S, T), ".4f")
    rows = []
    for t in (20.0, 30.0, 40.0):
        ws = plan.smooth_work(plan.streams(t)) / plan.smooth_work(plan.streams(0.0))
        rows.append([t, ws, equal_rate(ws, S, t)])
    r.table(["years", "w smooth", "equal rate"], rows, [".0f", ".3f", ".4f"])
    r.kv("present-value factor", v, ".4f")
    r.kv("annuity factor", annuity(R, T), ".3f", "a")
    r.line("a job that grows by g per year in constant money, no decay:")
    for g in (0.01, 0.03, 0.05):
        r.kv(f"  g = {g:g}", 100 * bill((1 + g) ** T, S, R, T), ".0f")
    c.save(r, "l_twowalls")
