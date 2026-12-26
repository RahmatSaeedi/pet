"""DS-VII tasks 3 to 5: land, layout, heavy route, growth. Output: expected/ds7_campus.txt"""
import numpy as np

import ds7_lib as d


def main():
    r = d.Report()
    x = d.land()
    r.line(f"task 3: footprint {x['F']:.0f} m2, x {x['ratio']} = {x['site']:.0f} m2; grid {x['grid']} m2; difference {x['site'] - x['grid']:.0f}")
    r.kv("ratio at which the land equals the grid", x["turn"], ".3f")
    r.kv("all units two storeys", x["two"], ".0f", "m2")
    r.line("scanners added, footprint of imaging, share of its 3600 m2 cell, land over footprint")
    for n in range(6):
        f = x["foot"]["T"] + n * x["add"]
        r.line(f"  {n}  {f:.0f}  {f / x['block']:.3f}  {x['site'] / (x['F'] + n * x['add']):.2f}")
    r.line(f"without the reactor building: {x['no_reactor']:.0f} m2, over the grid by {x['no_reactor'] / x['grid'] - 1:.3f}; ratio may fall {1 - x['grid'] / x['no_reactor']:.3f}")
    r.line()
    L = d.layouts()
    for nm, P, J, N in (("zoned", *d.zoned()), ("all", L["perms"], L["J"], L["N"])):
        r.line(f"task 4: price q from which a layout is first, {nm}")
        r.table(["q from", "J", "N_x", "layout"], [[q, J[i], N[i], d.name(P[i])] for q, i in d.price_steps(J, N)], [".2f", ".2f", ".0f", ""])
        r.line(f"  points on the front: {len(d.front(J, N))}")
    r.line("price of the zoning rule: " + "  ".join(f"q={q:.0f}: {100 * d.zoning_price(q):.1f} %" for q in (0, 1, 3, 5, 7, 10, 15)))
    P, J, N = d.zoned()
    for q in (5.0, 10.0):
        bad = [(f, y, d.name(P[k]), z) for f, y, k, ok, z in d.by_weight(q) if not ok]
        r.line(f"flow weights, q = {q:.0f}: {len(bad)} of 36 changes give another layout")
        for b in bad:
            r.line(f"    {b[0]} x {b[1]:.2f} -> {b[2]}, loss of the old one {100 * b[3]:.2f} %")
        ks = d.by_conflict(q)
        r.line(f"conflict scores, q = {q:.0f}: {sum(not k[3] for k in ks)} of {len(ks)} changes give another layout")
        rel = d.relations(P)
        ws = [k for _, _, k, *_ in d.by_weight(q)] + [k for _, _, k, _ in ks]
        r.line("    relations in all these first layouts: " + ", ".join(f"{k} {v[ws].mean():.2f}" for k, v in rel.items()))
        ts = d.by_trip(q)
        k0 = int(np.argmin(J + q * N))
        r.line(f"trip table, one row by a half, q = {q:.0f}: {sum(t != k0 for t in ts)} of {len(ts)} give another layout; relations "
               + ", ".join(f"{k} {v[ts].mean():.2f}" for k, v in rel.items()))
        k = d.no_reactor(q)
        r.line(f"no reactor trips, q = {q:.0f}: {d.name(P[k])}")
    r.line()
    r.line("the order in which the six flows choose their streets: 720 orders")
    al = set()
    for q in d.R("ds7.layout_price")["q_list"]:
        o = d.by_order(q)
        al |= o["winners"]
        r.line(f"  q={q:4.0f}: {o['kinds']:3d} first layouts; order of Ch 43 agrees in {o['same']:3d} of {o['n']}; "
               + ", ".join(f"{k} {v:.2f}" for k, v in o["share"].items()))
    r.line(f"  different first layouts over these prices: {len(al)}; by chance " + ", ".join(f"{k} {v:.2f}" for k, v in o["chance"].items()))
    x = d.kept_loss(10.0)
    r.line(f"  Z5 kept at q = 10: loss over the best of the same order, median {100 * np.median(x):.1f} %, above 5 % in {100 * (x > 0.05).mean():.0f} % of the orders, at most {100 * x.max():.1f} %")
    r.line(f"  a zoned layout beats the designer's in both numbers in {d.designer_beaten()} of 720 orders")
    b = d.best_streets()
    r.line("best streets (stored by ds7_streets): winner, price of processing in the middle row, of imaging beside administration")
    for q in (5, 7, 10, 12, 15, 20, 30, 40):
        k = d.best_winner(q)
        r.line(f"  q={q:2d} {d.name(P[k])} J {J[k]:.1f} N_x {b['zoned'][k]:.0f}; {100 * d.relation_price(q, 'Pmid'):+.1f} %, {100 * d.relation_price(q, 'TA'):+.1f} %")
    s = d.order_scores()
    for q, i in d.price_steps(J, N):
        r.line(f"  {d.name(P[i])}: N_x from {s[:, i].min():.0f} to {s[:, i].max():.0f}")
    r.line()
    t = d.route()
    r.line(f"task 5: plug thickness {t['t']:.4f} m; corridor for plug {t['plug']:.4f}, for yoke {t['yoke']:.4f} m")
    r.kv("clearance at which the yoke passes 1.8 m", t["c_turn"], ".4f", "m")
    r.kv("each cm of clearance widens the corridor by", 100 * t["per_c"], ".2f", "cm")
    r.kv("plug thickness from which the plug governs", t["t_turn"], ".3f", "m")
    r.kv("  over today's", t["t_turn"] / t["t"] - 1, ".3f")
    for f in d.factors():
        r.line(f"  x {f:.2f}: plug thickness -> {max(t['need'](t['t'] * f, t['pw'], t['c']), t['yoke']):.3f}; "
               f"clearance -> {t['need'](t['yL'], t['yw'], t['c'] * f):.3f} m")
    r.kv("longest plug a 2.0 m corridor turns", t["reach"](2.0), ".3f", "m")
    r.line(f"half yoke that passes 1.8 m: width {t['yw_turn']:.3f} m ({100 * (t['yw_turn'] / t['yw'] - 1):.1f} %) or length {t['yL_turn']:.3f} m ({100 * (t['yL_turn'] / t['yL'] - 1):.1f} %)")
    r.kv("plug mass (Ch 44)", d.val(44, "route.plug_mass_t"), ".3f", "t")
    r.line()
    g = d.growth()
    r.line("growth, expected present value (million): " + "  ".join(f"{k} {v:.3f}" for k, v in g.items()))
    for s_ in ("low", "base", "high"):
        r.line(f"  only {s_}: " + "  ".join(f"{k} {v:.3f}" for k, v in d.growth(probs={s_: 1.0}).items()))
    T = d.growth_tests()
    r.line(f"cost inputs changed alone: {len(T)} tests, same order in {sum(k[2] for k in T)}")
    r.kv("smallest lead of modular over provision", min(k[3]["provision"] - k[3]["modular"] for k in T), ".3f")
    r.kv("lead today", g["provision"] - g["modular"], ".3f", "million")
    r.kv("modular surcharge equal to provision", d.surcharge_turn(), ".3f")
    r.kv("loss of works below which the late way beats modular", d.disruption_turn(), ".3f", "million/a")
    for s_ in (0.15, 0.30):
        r.kv(f"cost of the place at which modular equals provision, surcharge {s_:.2f}", d.place_limit(s_), ".3f", "million")
    r.line("need never comes: " + "  ".join(f"{k} {v:.2f}" for k, v in d.never().items())
           + "; with probability 0.9: " + "  ".join(f"{k} {v:.2f}" for k, v in d.with_never(0.9).items()))
    r.kv("late below modular at any probability of 'never'", str(any(d.with_never(p / 100)["retrofit"] < d.with_never(p / 100)["modular"] for p in range(100))))
    r.kv("loss of a closure in the modular way at which it equals provision", d.closure_turn(), ".3f", "million/a")
    r.kv("0.43 million over the footprint of five scanners", 1e6 * d.place_limit(0.15) / (5 * d.land()["add"]), ".0f", "per m2")
    w = d.rework()
    r.line(f"rework of a concept decision {w['concept']:.1f}, mean {w['mean']:.2f}")
    d.save("ds7_campus", r)
    assert np.isfinite(g["modular"])


if __name__ == "__main__":
    main()
