r"""Figure data of Chapter 68 (numbers only, diagrams/data/ch68-*.csv)."""
import math

import numpy as np

import common as c
import inventory as inv
import l_cut
import l_twowalls as z
import model as m
import plan
from homayoun.report import write_csv


def w(name, head, rows):
    write_csv(f"diagrams/data/ch68-{name}.csv", head, rows, ".5g")


if __name__ == "__main__":
    ts = [0.0, 1.0, 2.0, 3.0, 5.0, 7.5, 10.0, 15.0, 20.0, 30.0, 40.0, 50.0, 60.0, 75.0, 90.0, 100.0]
    rows = []
    for t in ts:
        x = inv.component("grid", t)
        rows.append([t] + [max(x[n], 1.0) for n in ("Co-60", "Fe-55", "Mn-54", "Ni-63", "Ni-59")])
    w("clock", ["t", "co60", "fe55", "mn54", "ni63", "ni59"], rows)
    w("cut", ["t", "d1", "d2"], [[t, l_cut.depth(t, "1MeV", "frozen"), l_cut.depth(t, "2MeV", "frozen")] for t in ts])
    PY = inv.DUTY_EXACT * m.YEAR
    pg, pb = inv.pos_of("grid"), inv.pos_of("reflbox")
    KCO, KBOX = (m.rate_per_atom(c.SIG_CO + c.I0_CO / q["f"], q["phi_th"]) * PY for q in (pg, pb))
    KNI, KNI63 = (m.rate_per_atom(inv.XS[k], pg["phi_th"]) * PY for k in ("ni62_ng_b", "ni63_ng_b"))
    # build-up over the life and decay after it, as a share of the largest value possible at this flux
    rows = []
    for t in np.linspace(0, 80, 81):
        r = [t]
        for n, u, b in (("Co-60", KCO, 0.0), ("Co-60", 0.0, 0.0), ("Co-60", KBOX, 0.0), ("Ni-63", KNI, KNI63)):
            lam = c.lam_a(n)
            tt = min(t, 40.0)
            y = lam / (lam + b - u) * (math.exp(-u * tt) - math.exp(-(lam + b) * tt))
            r.append(100 * y * (math.exp(-lam * (t - 40.0)) if t > 40 else 1.0))
        rows.append(r)
    w("build", ["t", "co60", "const", "box", "ni63"], rows)
    # the wall: sum of ratios against depth, today and after waiting
    w("wall", ["x", "now", "later"], [[x, z.index(z.CO, z.EU, 0) * math.exp(-x / z.L68), z.index(z.CO, z.EU, z.T) * math.exp(-x / z.L68)] for x in range(0, 151, 5)])
    d0, d59 = z.depth(z.CO, z.EU, z.L68, 0), z.depth(z.CO59, z.EU59, z.L59, 0)
    rows = []
    for t in np.linspace(0, 40, 81):
        rows.append([t, 100 * math.exp(-z.LCO * t), 100 * z.depth(z.CO, z.EU, z.L68, t) / d0, 100 * z.depth(z.CO59, z.EU59, z.L59, t) / d59])
    w("wait", ["t", "co", "pool", "cycl"], rows)
    w("cost", ["r", "both", "stone", "decay"], [[100 * r, 100 * z.bill(z.W_MAIN, z.S, r, z.T), 100 * z.bill(1.0, z.S, r, z.T), 100 * z.bill(z.W_MAIN, z.S, 0.0, z.T)]
                                                for r in np.linspace(0, 0.08, 41)])
    p5 = m.sinking_payment(1.0, 0.05, 40.0)
    w("fund", ["t", "b5", "b3"], [[k, 100 * m.fund_balance(p5, 0.05, k), 100 * m.fund_balance(p5, 0.03, k)] for k in range(0, 41)])
    w("survey", ["f", "n"], [[f, max(1.0, (1.645 * 0.6 * f / (1 - f)) ** 2)] for f in np.linspace(0.4, 0.93, 54)])
    w("copies", ["t", "k1", "k2", "k3"], [[t] + [100 * m.survival_copies(m.survival(0.01, t), k) for k in (1, 2, 3)] for t in range(0, 101, 5)])
    print("figdata: 9 csv written")
    # numbers typed into bar figures
    r = c.Report()
    r.line("numbers typed into the bar figures")
    names = ("H-3", "Fe-55", "Co-60", "Ni-63", "Mn-54")
    rows = []
    for t in (0.0, z.T):
        tot = {n: 0.0 for n in names}
        for k, v in inv.COMP.items():
            for n, a in inv.component(k, t).items():
                if n in tot:
                    tot[n] += a * v["mass_kg"] * 1000 / 1e12
        rows.append([t] + [tot[n] for n in names] + [sum(tot.values())])
    r.table(["a"] + list(names) + ["sum"], rows, [".0f"] + [".4g"] * 6)
    rows = []
    for t in (0.0, z.T):
        st = {s["name"]: s for s in plan.streams(t)}
        rows.append([t, st["concrete"]["volume_m3"], sum(s["volume_m3"] for n, s in st.items() if n != "concrete"), st["concrete"]["mass_kg"] / 1000])
    r.table(["a", "concrete m3", "other m3", "concrete t"], rows, [".0f", ".2f", ".2f", ".1f"])
    c.save(r, "l_figs")
