"""Side numbers of the campus lessons: how the travel cost splits over the flows,
how far the results move with the weights, every start of the swap search, the
late option with and without its one-year lag, scenario-weighted saving, and the
short chains of the delivery and space lessons. Output: expected/l_more.txt"""
import itertools
import math

import numpy as np

import common as c
from common import Report, m
from l_e3_search import LAY_A, LAY_B, zoned_mask
from we4_staging import pv_with

PROB = {"low": 0.25, "base": 0.5, "high": 0.25}


def by_flow(perms):
    """Unweighted trip-steps of each flow for every layout."""
    rr, cc = perms // 3, perms % 3
    out = {f: np.zeros(len(perms)) for f in m.FLOWS}
    for f, i, j, n in m.flow_pairs():
        a = (rr[:, i], cc[:, i]) if i < 9 else m.GATE_XY[i - 9]
        b = (rr[:, j], cc[:, j]) if j < 9 else m.GATE_XY[j - 9]
        out[f] += n * (np.abs(a[0] - b[0]) + np.abs(a[1] - b[1]))
    return out


def rank(perms):
    """Index of each permutation in lexicographic order."""
    out = np.zeros(len(perms), dtype=np.int64)
    for i in range(9):
        out += (perms[:, i + 1:] < perms[:, i:i + 1]).sum(axis=1) * math.factorial(8 - i)
    return out


def main():
    r = Report()
    perms = np.array(list(itertools.permutations(range(9))), dtype=np.int8)
    F, w = by_flow(perms), m.weights()
    tot = sum(w[f] * F[f] for f in m.FLOWS)
    fmt = lambda k: "/".join("".join(x) for x in m.grid_from_perm(tuple(perms[k])))
    k0, mask = int(np.argmin(tot)), zoned_mask(perms)
    r.line("share of each flow in the total affinity (weight x trips)")
    trips = {f: sum(n for g, _, _, n in m.flow_pairs() if g == f) for f in m.FLOWS}
    s = sum(w[f] * trips[f] for f in m.FLOWS)
    pa, pb = m.perm_from_grid(LAY_A), m.perm_from_grid(LAY_B)
    ca, cb = m.cost_by_flow(pa), m.cost_by_flow(pb)
    r.table(["flow", "w x trips", "share %", "share % if all w = 1", "J_A - J_B"],
            [[f, w[f] * trips[f], 100 * w[f] * trips[f] / s, 100 * trips[f] / sum(trips.values()), ca[f] - cb[f]] for f in m.FLOWS],
            ["", ".1f", ".1f", ".1f", ".1f"])
    r.kv("total affinity / J_A - J_B", f"{s:.1f} / {sum(ca.values()) - sum(cb.values()):.1f}")
    r.line()
    r.line("price of the zoning rule and excess cost of the old optimum when weights change")
    one = []
    for f in m.FLOWS:
        for x in (0.5, 2.0):
            t = tot + (x - 1) * w[f] * F[f]
            one.append((t[mask].min() / t.min() - 1, t[k0] / t.min() - 1))
    r.kv("one weight x 0.5 or x 2: zoning, lowest / highest %", f"{100 * min(o[0] for o in one):.2f} / {100 * max(o[0] for o in one):.2f}")
    rng = np.random.default_rng(43)
    for h in (0.10, 0.25, 0.50):
        z, g = [], []
        for _ in range(1000):
            t = sum(w[f] * rng.uniform(1 - h, 1 + h) * F[f] for f in m.FLOWS)
            z.append(100 * (t[mask].min() / t.min() - 1))
            g.append(100 * (t[k0] / t.min() - 1))
        r.kv(f"all weights within {100 * h:.0f} %, 1000 draws: zoning median / highest %; old optimum highest %",
             f"{np.median(z):.2f} / {max(z):.2f}; {max(g):.2f}")
    r.line()
    r.line("lighter weight for the two product trips that start at the reactor line (R-P, P-L)")
    codes = m.nodes()
    sub = np.zeros(len(perms))
    for f, i, j, n in m.flow_pairs():
        if f == "product" and {codes[i], codes[j]} in ({"R", "P"}, {"P", "L"}):
            sub += n * (np.abs(perms[:, i] // 3 - perms[:, j] // 3) + np.abs(perms[:, i] % 3 - perms[:, j] % 3))
    for x in (0.04, 0.8):
        t = tot + (x - w["product"]) * sub
        k = int(np.argmin(t))
        r.kv(f"weight {x}: lowest J, layout, old optimum above it %", f"{t[k]:.1f}  {fmt(k)}  {100 * (t[k0] / t[k] - 1):.2f}")
    r.line()
    r.line("swap search from every one of the 362880 starts")
    nxt, val = np.arange(len(perms)), tot.copy()
    for a, b in itertools.combinations(range(9), 2):
        q = perms.copy()
        q[:, [a, b]] = q[:, [b, a]]
        ix = rank(q)
        better = tot[ix] < val - 1e-9
        nxt[better], val[better] = ix[better], tot[ix][better]
    end = nxt.copy()
    while True:
        e2 = nxt[end]
        if (e2 == end).all():
            break
        end = e2
    fin = tot[end]
    p1 = float((fin < tot.min() + 1e-6).mean())
    r.kv("reach the lowest cost", p1, ".4f")
    r.kv("local minima", int((nxt == np.arange(len(perms))).sum()), "d")
    r.kv("mean / highest final cost above the lowest %", f"{100 * (fin.mean() / tot.min() - 1):.2f} / {100 * (fin.max() / tot.min() - 1):.2f}")
    kw = int(end[np.argmax(fin)])
    r.kv("the highest local minimum", f"{fmt(kw)}  {tot[kw]:.1f}; its best swap gives {min(tot[rank(sw(perms[kw:kw + 1], a, b))[0]] for a, b in itertools.combinations(range(9), 2)):.1f}")
    r.kv("five starts, at least one reaches it", 1 - (1 - p1) ** 5, ".3f")
    r.line()
    r.line("late option, middle scenario, million")
    base = pv_with("retrofit", "base")
    noc = pv_with("retrofit", "base", disruption_per_year_of_works=0.0)
    lag0 = lambda **o: _lag0("base", **o)
    r.kv("as modelled / no closure", f"{base:.3f} / {noc:.3f}")
    r.kv("same year as the need / and no closure / and new-work price",
         f"{lag0():.3f} / {lag0(disruption_per_year_of_works=0.0):.3f} / {lag0(disruption_per_year_of_works=0.0, retrofit_multiplier=1.0):.3f}")
    r.kv("prepared", pv_with("provision", "base"), ".3f")
    r.kv("expected value, no closure: with lag / without / prepared",
         f"{sum(p * pv_with('retrofit', s_, disruption_per_year_of_works=0.0) for s_, p in PROB.items()):.3f} / "
         f"{sum(p * _lag0(s_, disruption_per_year_of_works=0.0) for s_, p in PROB.items()):.3f} / {sum(p * pv_with('provision', s_, disruption_per_year_of_works=0.0) for s_, p in PROB.items()):.3f}")
    r.kv("expected value, closure, same year", sum(p * _lag0(s_) for s_, p in PROB.items()), ".3f")
    k_ = m.reg("expansion_costs")
    a = k_["expansion_area_per_scanner_m2"] * k_["cost_per_m2_gross"]
    sav = a * (k_["retrofit_multiplier"] - 1) + k_["disruption_per_year_of_works"]
    yr = {s_: next(t for t in range(60) if m.scanners_needed(s_, t) >= 4) for s_ in PROB}
    ev = {s_: PROB[s_] * sav / (1 + k_["discount_rate"]) ** t for s_, t in yr.items()}
    r.kv("fourth scanner: year and p* by scenario", "  ".join(f"{s_} {t} {m.breakeven_probability(t)[2]:.3f}" for s_, t in yr.items()))
    r.kv("weighted present saving, thousand: all / within 20 years", f"{sum(ev.values()) / 1e3:.1f} / {sum(v for s_, v in ev.items() if yr[s_] <= 20) / 1e3:.1f}")
    r.line()
    h = c.data.half_life("F-18", "min")
    dl, _ = m.deliveries()
    ship = sum(x["a_ship"] for x in dl) / 1e3
    r.kv("activity at departure, GBq; before 20 min loading", f"{ship:.2f} / {ship * 2 ** (20 / h):.2f}")
    r.kv("ten minutes later, % more", 100 * (2 ** (10 / h) - 1), ".1f")
    r.kv("patients the departure activity could serve at once", ship * 1e3 / m.reg("delivery")["dose_activity_MBq_at_injection"], ".1f")
    r.kv("one dose at arrival, MBq at departure", "  ".join(f"{250 * x['f_arrive']:.0f}" for x in dl))
    rows_, ratio = m.space()
    net, gro, foot = (sum(x[k] for x in rows_) for k in (1, 3, 5))
    r.kv("gross/net, footprint/gross, land/net", f"{gro / net:.3f} {foot / gro:.3f} {foot * ratio / net:.2f}")
    r.kv("land if every unit had two floors, m2", gro / 2 * ratio, ".0f")
    r.kv("mean factor weighted by net area", sum(x[1] * x[2] for x in rows_) / net, ".3f")
    r.kv("twenty years, middle: population x, rate x", f"{1.012 ** 20:.2f} {1.025 ** 20:.2f}")
    r.kv("one point more growth of the rate, year 20, %", 100 * ((1.035 / 1.025) ** 20 - 1), ".1f")
    r.save(c.OUT + "l_more.txt")


def sw(p, a, b):
    q = p.copy()
    q[:, [a, b]] = q[:, [b, a]]
    return q


def _lag0(scn, **over):
    orig = m.option_npv
    m.option_npv = lambda o, s_: orig(o, s_, lag=0)
    try:
        return pv_with("retrofit", scn, **over)
    finally:
        m.option_npv = orig


if __name__ == "__main__":
    main()
