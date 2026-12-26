"""Plot data for the Chapter 25 lesson figures (diagrams/data/ch25-*.csv).

Every curve is computed with the same functions the lessons' programs use;
nothing here is a new model. One CSV per figure:

  ch25-sat        saturation factor against t / T1/2, and four products at 7 d
  ch25-delivery   activity / saturation through irradiation and the trip
  ch25-target     Lu-176 left in three positions
  ch25-stop       loss from a 1 d stop at day ts of a 14 d run
  ch25-harvest    Lu-177 after the end of irradiation, Yb route
  ch25-tellurium  I-131 during and after a 5 d run, network and "instant" model
  ch25-carrier    Lu-177 share of the lutetium atoms, Yb route, two targets
  ch25-enrich     activity per mg of the fresh lutetium and per mg of the
                  lutetium left, against theta176
  ch25-trace      impurity per Lu-177 activity at EOB and delivery
  ch25-tangent    A(T) of Lu-177 and the tangent from (-tau, 0)
  ch25-tornado    elasticities at 7 d
  ch25-sched      slot-days of the plans of the schedule lesson
  ch25-cu64       SA / SA_free of four copper-64 routes
  ch25-mo99       Lu-176 and Mo-98 rates against f, relative to f = 23

    python companion/ch25/figures.py
"""
from __future__ import annotations

import math

import numpy as np

import common as c
from common import m, data
from homayoun.report import write_csv
from homayoun.chapters import load

D = c.DAY
H = c.HOUR


def sat():
    xs = np.linspace(0.0, 7.0, 141)
    write_csv("diagrams/data/ch25-sat.csv", ["x", "S"],
              [[x, 1.0 - 2.0 ** (-x)] for x in xs])
    rows = []
    for nuc in ("Cu-64", "Mo-99", "Lu-177", "I-131"):
        x = 7.0 * D / (math.log(2) / m.lam(nuc))
        if x <= 7.0:                  # Cu-64 (13 half-lives) is off the axis
            rows.append([x, 1.0 - 2.0 ** (-x)])
    write_csv("diagrams/data/ch25-sat-pts.csv", ["x", "S"], rows)


def delivery():
    dv = data.reg("ch25.delivery")
    t_del = (dv["cool_h"] + dv["ship_h"]) / 24.0
    T = 7.0
    rows = []
    for t in np.linspace(0.0, T + t_del, 191):
        row = [t]
        for nuc in ("Lu-177", "Mo-99", "Cu-64"):
            lam = m.lam(nuc) * D
            s = 1 - math.exp(-lam * min(t, T))
            row.append(s if t <= T else s * math.exp(-lam * (t - T)))
        rows.append(row)
    write_csv("diagrams/data/ch25-delivery.csv", ["t_d", "lu", "mo", "cu"], rows)


def target():
    r = {k: c.r_ng("Lu-176", k) for k in ("core", "trap", "trap_centre")}
    write_csv("diagrams/data/ch25-target.csv", ["t_d", "core", "trap", "centre"],
              [[t] + [math.exp(-r[k] * t * D) for k in ("core", "trap", "trap_centre")]
               for t in np.linspace(0, 28, 113)])


def stop():
    lc = load(25, "l_c_cycles")
    T, toff = 14.0 * D, 1.0 * D
    rows = []
    for ts in np.arange(0.0, 13.01, 0.5):
        row = [ts]
        for burn in (False, True):
            net, _ = lc.build(burn, burn)
            row += [100 * lc.stop_loss(net, ts * D, toff, T, False),
                    100 * lc.stop_loss(net, ts * D, toff, T, True)]
        rows.append(row)
    write_csv("diagrams/data/ch25-stop.csv",
              ["ts", "plain_fix", "plain_ext", "burn_fix", "burn_ext"], rows)


def harvest():
    ld = load(25, "l_d_chain")
    sc, a1, a2, a3 = ld.rates()
    cols = []
    for T_d in (0.5, 1.0, 7.0):
        T = T_d * D
        n2 = float(m.two_step(1.0, sc["r176"], a1, a2, T))
        n3 = float(ld.n3_closed(T, sc, a1, a2, a3))
        cols.append([ld.after_eob(n2, n3, t * H, sc)[1] / n3
                     for t in np.linspace(0, 24, 97)])
    write_csv("diagrams/data/ch25-harvest.csv", ["t_h", "T05", "T1", "T7"],
              [[t, cols[0][i], cols[1][i], cols[2][i]]
               for i, t in enumerate(np.linspace(0, 24, 97))])


def tellurium():
    sc = c.te_scenario()
    net = c.te_network(sc)
    n0 = [c.te_atoms(sc), 0, 0, 0]
    lam = sc["lam_i"]
    p = sc["r130"] * n0[0]
    T = 5.0
    rows = []
    for t in np.linspace(0.0, 12.0, 145):
        if t <= T:
            n = net.advance(n0, t * D, True)
            inst = p * (1 - math.exp(-lam * t * D))
        else:
            n = net.advance(net.advance(n0, T * D, True), (t - T) * D, False)
            inst = p * (1 - math.exp(-lam * T * D)) * math.exp(-lam * (t - T) * D)
        rows.append([t, n[3] * lam / 1e9, inst / 1e9])
    write_csv("diagrams/data/ch25-tellurium.csv", ["t_d", "network", "instant"], rows)


def carrier():
    sc = c.yb_scenario()
    rows = []
    for T_d in np.linspace(0.5, 21.0, 42):
        row = [T_d]
        for th176, th174 in ((data.abundance("Yb-176"), data.abundance("Yb-174")),
                             (sc["th176"], sc["th174"])):
            s2 = dict(sc, th176=th176, th174=th174)
            a = c.yb_atoms(s2)
            n = c.yb_network(s2).advance([a["n176"], 0, 0, a["n174"], 0, 0],
                                         T_d * D, True)
            row.append(n[2] / (n[2] + n[5]))
        rows.append(row)
    write_csv("diagrams/data/ch25-carrier.csv", ["T_d", "natural", "enriched"], rows)


def enrich():
    le = load(25, "l_e_enrich")
    nat = data.abundance("Lu-176")
    rows = []
    for th in np.linspace(nat, 0.99, 40):
        A, a, n = le.lu_case(float(th), 7 * D)
        mg = a["n_total"] * m.element_weight("Lu") / c.NA * 1e3
        rows.append([th, A / mg / 1e9, c.sa_lu_left(n)])
    write_csv("diagrams/data/ch25-enrich.csv", ["theta", "A_GBq_mg", "SA_left"], rows)


def trace():
    lt = load(25, "l_f_trace")
    trace_activity, TRACES = lt.trace_activity, lt.TRACES
    sc = c.lu_direct()
    at = c.lu_atoms(sc)
    net = c.lu_network(sc)
    n = net.advance([at["n175"], at["n176"], 0, 0], sc["t_irr"], True)
    dv = data.reg("ch25.delivery")
    t_del = (dv["cool_h"] + dv["ship_h"]) * H
    a_eob = n[2] * sc["lam177"]
    a_del = net.advance(n, t_del, False)[2] * sc["lam177"]
    ppm = data.reg("ch25.trace_ppm")
    rows = []
    for i, (el, nuc, prod, th) in enumerate(TRACES):
        e = trace_activity(ppm[el], sc["mass_mg"], el, nuc, prod, th, sc["t_irr"])
        d = e * math.exp(-m.lam(prod) * t_del)
                # an activity that has decayed to nothing is left out of the log axis
        rows.append([i + 1, e / a_eob * 1e6, d / a_del * 1e6 if d > 0 else float("nan")])
    write_csv("diagrams/data/ch25-trace.csv", ["i", "eob", "del"], rows)


def tangent():
    lo = load(25, "l_g_opt")
    species, make_activity = lo.species, lo.make_activity
    p, b, a, lam = species()[0][1]
    f = make_activity(p, b, a, lam)
    tau = float(data.reg("ch25.delivery")["turnaround_d"])
    tr, _ = m.optimum_rate(f, tau * D, 60 * D)
    T_star = tr / D
    a_star = f(tr)
    a_max = f(m.t_max(b, a))
    rows = [[T, f(T * D) / a_max] for T in np.linspace(0, 28, 113)]
    write_csv("diagrams/data/ch25-tangent.csv", ["T", "A"], rows)
    s = a_star / a_max / (T_star + tau)
    write_csv("diagrams/data/ch25-tangent-line.csv", ["T", "A"],
              [[-tau, 0.0], [T_star, a_star / a_max], [8.0, s * (8.0 + tau)]])
    write_csv("diagrams/data/ch25-tangent-pts.csv", ["T", "A"],
              [[T_star, a_star / a_max], [m.t_max(b, a) / D, 1.0]])


def tornado():
    gs = load(25, "l_g_sens")
    names = ("phi", "sig", "g", "f", "burn")
    write_csv("diagrams/data/ch25-tornado.csv", ["i", "E7", "E14"],
              [[i + 1, gs.elasticity(n, 7 * D), gs.elasticity(n, 14 * D)]
               for i, n in enumerate(names)])


def cu64():
    w3 = load(25, "we3_cu64")
    cu, core, n63, ntot, n_ng, nzn, n_np = w3.routes()
    rows = [[1, n_ng / ntot]]
    s = data.reg("ch25.cu_targets")
    # (n,p) on zinc with 1 and 10 ppm of copper in the zinc
    for k, ppm in ((2, 1.0), (3, 10.0)):
        n_cu = ppm * 1e-6 * float(s["zn_mass_mg"]) * 1e-3 * c.NA / m.element_weight("Cu")
        rows.append([k, n_np / (n_np + n_cu)])
    rows.append([4, 1.0 / (1.0 + 0.097)])          # cyclotron, Chapter 3 WE
    write_csv("diagrams/data/ch25-cu64.csv", ["i", "sa_ratio"], rows)


def mo99():
    p = c.pos("trap")
    s0, i0, _ = c.xsd("Lu-176")
    g = m.lu176_g()
    base_lu = m.rate_capture(s0, i0, g, p)
    base_mo = m.rate_capture(*c.xsd("Mo-98"), p)
    rows = []
    for f in np.linspace(8.0, 40.0, 65):
        q = dict(p, f=float(f))
        rows.append([f, m.rate_capture(s0, i0, g, q) / base_lu,
                     m.rate_capture(*c.xsd("Mo-98"), q) / base_mo])
    write_csv("diagrams/data/ch25-mo99.csv", ["f", "lu", "mo"], rows)


def indirect():
    ld = load(25, "l_d_chain")
    sc, a1, a2, a3 = ld.rates()
    tt = np.linspace(0.0, 21.0, 85)
    write_csv("diagrams/data/ch25-indirect2.csv", ["t_d", "burn", "noburn"],
              [[t, float(ld.n3_closed(t * D, sc, a1, a2, a3)),
                float(ld.n3_closed(t * D, sc, a1, a2, sc["lam177"]))] for t in tt])
    lev = sc["r176"] / a3
    write_csv("diagrams/data/ch25-indirect-level.csv", ["t_d", "y"],
              [[0.0, lev], [21.0, lev]])


def isomer():
    isomer_ratio = load(25, "l_f_isomer").isomer_ratio
    dv = data.reg("ch25.delivery")
    w = (dv["cool_h"] + dv["ship_h"]) / 24.0
    write_csv("diagrams/data/ch25-isomer2.csv", ["t_d", "eob", "deliv", "wait14"],
              [[t, isomer_ratio(t), isomer_ratio(t, w), isomer_ratio(t, 14.0)]
               for t in np.linspace(0.5, 21.0, 42)])


def trade():
    state = load(25, "l_g_trade").state
    tau = float(data.reg("ch25.delivery")["turnaround_d"])
    rows = []
    for T in np.linspace(0.5, 28.0, 56):
        s = state(T)
        rows.append([T, s["A_del"], 100 * s["burnt"], s["ratio_del"], s["sa"],
                     s["A_del"] / (T + tau)])
    amax, smax, pmax = (max(r[k] for r in rows) for k in (1, 4, 5))
    write_csv("diagrams/data/ch25-trade2.csv",
              ["T_d", "A_rel", "used", "ratio_e4", "sa_rel", "perday_rel"],
              [[r[0], r[1] / amax, r[2] / 100.0, r[3] / 1e-4, r[4] / smax,
                r[5] / pmax] for r in rows])


def index():
    """ch25-index: activity per gram of target per day, and the share of the
    carrier-free specific activity, read from the hand-over (one source)."""
    ho = load(25, "handover")
    d = ho.build()
    free = c.sa_free_gbq_per_mg("Lu-177")
    pre = ("mo_ng.Mo-99.phi_th_trap", "cu_np.Cu-64.phi_fast_core",
           "cu_ng.Cu-64.phi_th_trap", "i131_te.I-131.phi_th_trap",
           "lu_yb.Lu-177.phi_th_trap", "lu_direct.Lu-177.phi_th_trap")
    rows = []
    for i, k in enumerate(pre):
        phi = (d[k + ".eob.A_GBq"]["value"] / d[k + ".basis.target_mass_mg"]["value"]
               * 1e3 / d[k + ".basis.t_irr_d"]["value"])
        if k + ".eob.SA_over_SAfree" in d:
            sa = d[k + ".eob.SA_over_SAfree"]["value"]
        elif k.startswith("lu_direct"):
            sa = d[k + ".eob.SA_GBq_per_mg_Lu"]["value"] / free
        else:
            sa = float("nan")
        rows.append([i + 1, phi, sa])
    write_csv("diagrams/data/ch25-index.csv", ["i", "phi", "sa"], rows, ".4g")


def main():
    for fn in (sat, delivery, target, stop, harvest, tellurium, carrier, enrich,
               trace, tangent, tornado, cu64, mo99, indirect, isomer, trade, index):
        fn()
    print("figures: 17 plot data sets written")


if __name__ == "__main__":
    main()
