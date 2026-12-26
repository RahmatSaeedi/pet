"""Extra WE (N): the benchmark fast and slow loss-of-flow transients with
the chapter's teaching model, compared with the published ANL (PARET)
peaks; then the part ANL did not compute (flow reversal)."""
import math

import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.report import Report

P_init = float(data.reg("hrr_safety13.lof_initial_power"))
anl = {1.0: data.reg("hrr_safety13.anl_lof_fast_leu"),
       25.0: data.reg("hrr_safety13.anl_lof_slow_leu")}
r = Report()
r.line("Benchmark LOF (exp coastdown, trip at 85 % flow, 12 MW) vs ANL LEU")
rows, rows2 = [], []
for tau in data.reg("hrr_safety13.lof_tau_s"):
    tau = float(tau)
    M = c.lof_model(lambda t, tau=tau: math.exp(-t / tau), P_init=P_init)
    nm = M.kin.m
    te = np.concatenate((np.linspace(0, 20, 4001), np.linspace(20.02, 300, 7000)))
    t, Y, t_trip, (Tf0, Tc0) = m.lof_simulate(M, 300.0, t_eval=te)
    Tf, Tc, W = Y[1 + nm], Y[2 + nm], Y[3 + nm]
    t15 = tau * math.log(1 / 0.15)
    early = t <= t15
    hc = c.hot_channel(M.Tin, Tf, Tc)
    Tout = 2 * Tc - M.Tin
    a = anl[tau]
    rows.append([f"{tau:.0f} s", t_trip, float(hc[early].max()), a["fuel_C"],
                 float(Tout[early].max()), a["outlet_C"]])
    k = np.where(W < 0)[0]
    t_rev = float(t[k[0]]) if len(k) else math.nan
    late = t > t15
    i2 = int(np.argmax(np.where(late, Tf, -1)))
    rows2.append([f"{tau:.0f} s", t15, t_rev, float(Tf[i2]), float(t[i2]),
                  float(Tout[late].max()), float(W.min())])
r.table(["tau", "trip s", "hot fuel C", "ANL fuel", "outlet C", "ANL out"], rows,
        ["", ".3f", ".1f", ".1f", ".1f", ".1f"])
r.line("(model peaks up to 15 % flow; hot fuel = Ch 13 A-250 estimate on the")
r.line(" two-node temperatures; ANL: PARET hot channel, Table 26/27)")
r.line()
r.line("After 15 % flow (not computed by ANL): reversal and a second peak")
r.table(["tau", "t15 s", "W = 0 s", "Tf max C", "at s", "outlet C", "W min"],
        rows2, ["", ".2f", ".2f", ".2f", ".1f", ".1f", ".3f"])
r.line("(core-average two-node values; W in kg/s, negative = upward)")
r.save(c.out("we7_lof"))
