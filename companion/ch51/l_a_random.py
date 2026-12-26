"""The chapter puzzle with other numbers: is its answer a property of this one set of inputs?
Every input of the fan network (supply, five gaps, three fan curves, three filters, the common duct) is
multiplied by its own random factor between 1-x and 1+x (uniform, independent), 1500 sets for each x, fixed seed.
For each set: before; new fan on the common duct; new fan on its own duct; common duct alone (the new fan draws
air from elsewhere); both, with the cell flow held at its value before."""
import random

import common as c
import fans as fn
from homayoun.report import Report

NET, SH, OP = c.R("network"), c.R("shared"), c.R("opening")
lab, cell, new, k0 = fn.base_fans(c.R)
N, SEED = 1500, 5151
GAPS = ("A_corr_lab_m2", "A_lab_cell_m2", "A_corr_out_m2", "A_lab_out_m2", "A_cell_out_m2")


def vary(rng, x):
    f = lambda v: v * rng.uniform(1 - x, 1 + x)   # noqa: E731
    net = dict(NET, supply_corridor_m3_s=f(NET["supply_corridor_m3_s"]), **{g: f(NET[g]) for g in GAPS})
    fans = [dict(q, dp0=f(q["dp0"]), q0=f(q["q0"]), a=f(q["a"])) for q in (lab, cell, new)]
    return net, fans, f(k0)


def state(net, fans, k):
    p, q, fl, _ = fn.solve(net, fans, k, OP["Cd"], OP["rho_air_kg_m3"])
    cell_q = [qi for f, qi in zip(fans, q) if f["room"] == "h"][0]
    return dict(margin=p["l"] - p["h"], cell=p["h"], lh=fl["lh"], h0=fl["h0"], q=cell_q)


def share(s):
    """Share of all the air leaving the cell that goes to the laboratory."""
    back, out, fan = max(0.0, -s["lh"]), max(0.0, s["h0"]), max(0.0, s["q"])
    return back / (back + out + fan)


if __name__ == "__main__":
    r = Report()
    r.line(f"{N} random sets for each range, seed {SEED}; shares in percent of the sets")
    pub = {}
    for x in (0.10, 0.25, 0.50):
        rng = random.Random(SEED)
        n = dict.fromkeys(("rev", "pair", "own", "common", "held", "shrink", "less", "gauge", "gauge_rev", "bad0", "out_common", "blown"), 0)
        shares = []
        for _ in range(N):
            net, (L, C, W), k = vary(rng, x)
            s0 = state(net, [L, C], k)
            both = state(net, [L, C, W], k)
            own = state(net, [L, C, dict(W, duct="own")], k)
            com = state(net, [L, C, dict(W, room="x")], k)
            held = state(net, [L, dict(room="h", fixed=s0["q"], a=0.0), W], k)
            rev = both["lh"] < 0
            n["bad0"] += s0["lh"] <= 0
            n["rev"] += rev
            n["pair"] += rev and own["lh"] >= 0 and com["lh"] >= 0
            n["own"] += own["lh"] < 0
            n["common"] += com["lh"] < 0
            n["held"] += held["lh"] < 0
            n["shrink"] += both["margin"] < s0["margin"]
            n["less"] += both["q"] < s0["q"]
            n["gauge"] += both["cell"] < s0["cell"]
            n["gauge_rev"] += rev and both["cell"] < s0["cell"]
            n["out_common"] += com["cell"] > 0
            if rev:
                shares.append(share(both))
                n["blown"] += both["q"] < 0
        shares.sort()
        pc = lambda v: 100.0 * v / N   # noqa: E731
        r.line(f"--- every input within +-{100 * x:.0f} %")
        for key, text in (("bad0", "wrong direction already before"), ("rev", "both: cell air to the laboratory"),
                          ("pair", "both, and neither of the two alone"), ("own", "new fan on its own duct: reversed"),
                          ("common", "common duct alone: reversed"), ("held", "cell flow held: reversed"),
                          ("out_common", "common duct alone: cell above outside"),
                          ("shrink", "margin laboratory minus cell smaller"), ("less", "cell fan delivers less"),
                          ("gauge", "cell lower against outside than before"), ("gauge_rev", "the same, and reversed")):
            r.line(f"  {text:<42s} {n[key]:5d}  {pc(n[key]):6.1f}")
            pub[f"rnd{100 * x:.0f}_{key}"] = pc(n[key])
        q = lambda a: 100 * shares[min(len(shares) - 1, int(a * len(shares)))]   # noqa: E731
        r.line(f"  reversed sets, share to the laboratory: 5 % {q(.05):.0f}, median {q(.5):.0f}, 95 % {q(.95):.0f}")
        r.line(f"  reversed sets, cell fan blown backwards: {100 * n['blown'] / len(shares):.0f} %")
        pub[f"rnd{100 * x:.0f}_s05"], pub[f"rnd{100 * x:.0f}_s50"], pub[f"rnd{100 * x:.0f}_s95"] = q(.05), q(.5), q(.95)
    r.save(c.out("l_a_random"))
    c.publish(**pub)
