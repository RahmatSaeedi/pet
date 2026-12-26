"""CSV data of the Chapter 27 figures (diagrams/data/ch27-*.csv)."""
from __future__ import annotations

import csv
import os

import common as c
from common import model
from homayoun.report import ROOT

OUT = os.path.join(ROOT, "diagrams", "data")


def write(name, header, rows):
    with open(os.path.join(OUT, name), "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh)
        w.writerow(header)
        w.writerows(rows)


def main():
    tab = model.reactor_table()
    order = sorted(tab.items(), key=lambda kv: -kv[1]["per_week"])
    write("ch27-capacity.csv", ["rank", "name", "per_week"],
          [(i, k.replace("/", "-"), v["per_week"]) for i, (k, v) in enumerate(order, 1)])
    rows = []
    for h in range(0, 289, 4):
        rows.append((h / 24.0, model.decay_factor(h, c.T_MO_H)))
    write("ch27-decay.csv", ["day", "frac"], rows)
    rows = [(d, model.saturation_fraction(c.LAM_MO, d * 86400.0)) for d in range(0, 31)]
    write("ch27-sat.csv", ["day", "frac"], rows)

    rows = []
    for k in range(0, 169):
        t = k * 3600.0
        if k == 0:
            rows.append((0.0, 0.0, 0.0))
            continue
        rows.append((k / 24.0, model.arrival_fraction("mo99", t),
                     model.arrival_fraction("i131", t)))
    write("ch27-arrival.csv", ["day", "mo99", "i131"], rows)
    from l_sixday import cost
    rows = []
    for t10 in range(10, 141):
        t = t10 / 20.0
        rows.append((t, *[cost(1.0, t, dl)[3] * 1000.0 for dl in (0.0, 12.0, 24.0)]))
    write("ch27-power.csv", ["day", "d0", "d12", "d24"], rows)
    from l_demand import solve as dem
    from common import data
    dd = dem()
    g_m = float(data.reg("nea27.growth_mature"))
    g_e = float(data.reg("nea27.growth_emerging"))
    base = float(data.reg("nea27.demand_2014_base"))
    rows = []
    for yr in range(2014, 2031):
        t = float(yr - 2014)
        rows.append((yr, base * model.demand_growth_factor(dd["s0"], t, g_m, g_e),
                     base * dd["s0"] * (1 + g_m) ** t,
                     base * (1 - dd["s0"]) * (1 + g_e) ** t))
    write("ch27-demand.csv", ["year", "total", "mature", "emerging"], rows)
    extra()


def extra():
    """Figures added in the rewrite."""
    import math
    from common import data
    from l_common import p_below, shared, table
    from l_ladder import solve as ladder
    from l_ng import solve as ng
    from l_waste import NUCS, activity
    from l_sixday import cost
    # activity against time, 1 = activity at the end of processing
    write("ch27-eop.csv", ["day", "frac"],
          [(h / 24.0, model.decay_factor(h, c.T_MO_H)) for h in range(-12, 193, 3)])
    # the same as curies of the puzzle shipment
    a0 = float(data.reg("ch27.puzzle_activity_ci"))
    write("ch27-puzzle.csv", ["day", "ci"],
          [(h / 24.0, a0 * model.decay_factor(h, c.T_MO_H)) for h in range(-12, 169, 3)])
    s = ladder()
    write("ch27-ladder.csv", ["step", "fis"],
          [(i, s[k] / 1e18) for i, k in enumerate(("bare", "eob", "eop", "six"), 1)])
    # grams of Mo per curie of Mo-99, after EOP, no processing loss
    x = ng()
    m_ng, m_f = c.CI / x["sa"], 1.0 / float(data.reg("nea27.sa_fission_min"))
    write("ch27-column.csv", ["day", "ng", "fis"],
          [(h / 24.0, m_ng / model.decay_factor(h, c.T_MO_H),
            m_f / model.decay_factor(h, c.T_MO_H)) for h in range(0, 337, 6)])
    # available capacity: P(available < x), ten units, q = 0.15
    _, cap, _ = table()
    q = float(data.reg("ch27.unit_out_probability"))
    _, cap9, _ = table(skip=c.STOPPED)
    write("ch27-outage.csv", ["cap", "p", "p9"],
          [(v / 1000.0, max(p_below(cap, [q] * 10, v + 1e-6), 1e-9),
            max(p_below(cap9, [q] * 9, v + 1e-6), 1e-9))
           for v in range(3000, 31001, 250)])
    d = c.DEMAND_WEEK
    write("ch27-common.csv", ["c", "d", "n"],
          [(100 * k / 200.0 * 0.1, 100 * shared(k / 2000.0, q, d),
            100 * shared(k / 2000.0, q, 1.35 * d)) for k in range(0, 101, 5)])
    # one weekly batch of the world: curies against days after EOB
    f = cost(c.DEMAND_WEEK, 5.0, c.DELAY_H)[1] / activity("Mo-99", 5.0)
    out = []
    for k in range(0, 101):
        t = 10.0 ** (-1 + 5.2 * k / 100.0)
        v = {n: f * activity(n, 5.0, t) for n in NUCS}
        long = v["Cs-137"] + v["Sr-90"]
        out.append([round(t, 5)] + [max(z, 1e-3) for z in
                   (v["Mo-99"], v["Xe-133"], v["I-131"], v["Sr-89"], v["Ce-144"], v["Pm-147"], long)])
    write("ch27-waste.csv", ["day", "mo", "xe", "i", "sr89", "ce", "pm", "long"], out)
    write("ch27-yields.csv", ["k", "u", "pu"],
          [(i, 100 * model.yield_cum(n), 100 * model.yield_cum(n, "Pu-239"))
           for i, n in enumerate(("Mo-99", "I-131", "Cs-137", "Sr-90"), 1)])
    assert math.isfinite(m_ng)


if __name__ == "__main__":
    main()
