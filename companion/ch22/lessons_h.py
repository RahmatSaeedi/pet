"""Lessons h (the LOF teaching model and its phases): l_lofmodel,
l_lofphases; plot data diagrams/data/ch22-lof.csv. Uses Chapter 12's
reference matrix and kinetics set (D-905/D-121) through common.lof_model."""
import math

import numpy as np

import common as c
import model as m
from homayoun import data
from homayoun.report import Report, write_csv

P_init = float(data.reg("hrr_safety13.lof_initial_power"))
tau_slow = float(data.reg("hrr_safety13.lof_tau_s")[1])
M = c.lof_model(lambda t: math.exp(-t / tau_slow), P_init=P_init)
nm = M.kin.m

# ------------------------------------------------------------ l_lofmodel
r = Report()
r.line("The LOF teaching model: constants and the initial steady state")
r.kv("states: n, 6 precursors, Tf, Tc, W", 1 + nm + 3)
r.kv("  decay groups, U-239, Np-239", f"{len(M.g_lam)}, 1, 1")
r.kv("initial total power (benchmark)", M.P_init / 1e6, ".1f", "MW")
Pf0 = M.pf0()
r.kv("initial fission power P_f0", Pf0 / 1e6, ".4f", "MW")
r.kv("decay share at equilibrium (groups)", M.g_a.sum(), ".5f")
r.kv("decay share after one cycle", M.g_H0.sum(), ".5f")
R = M.act[0]
r.kv("U-239 + Np-239 share", R * (M.act[3] + M.act[4]) / M.act[5], ".5f")
r.kv("fuel node Cf", M.Cf / 1e3, ".2f", "kJ/K")
r.kv("coolant node Cc", M.Cc / 1e3, ".2f", "kJ/K")
r.kv("core L/A", M.LA, ".2f", "1/m")
r.kv("Doppler, water coefficients", f"{M.af:.4e}, {M.ac:.4e}", "", "1/K")
r.kv("scram: worth, delay, insertion",
     f"{M.scram_worth / M.kin.beta:.0f} $, {M.scram_delay:.3f} s, {M.scram_time:.2f} s")
r.kv("trip at pump flow fraction", M.trip_flow, ".2f")
te = np.concatenate((np.linspace(0, 10, 501), np.linspace(10.05, 300, 5800)))
t, Y, t_trip, (Tf0, Tc0) = m.lof_simulate(M, 300.0, t_eval=te)
r.kv("steady Tf, Tc at 12 MW", f"{Tf0:.2f}, {Tc0:.2f} C")
r.kv("pump-driven pressure at t = 0", M.dp_drive0 / 1e3, ".3f", "kPa")
r.kv("inertia time (L/A) W0 / (2 dp)", M.LA * M.W0 / (2 * M.dp_drive0), ".4f", "s")
d = m.lof_rhs(0.0, Y[:, 0], M, None)
r.kv("max |dy/dt| at t = 0 (steady check)", float(np.max(abs(d[1 + nm:3 + nm]))), ".2e", "K/s")
r.save(c.out("l_lofmodel"))

# ------------------------------------------------------------ l_lofphases
Tf, Tc, W = Y[1 + nm], Y[2 + nm], Y[3 + nm]
n = Y[0]
H = Y[4 + nm:4 + nm + len(M.g_lam)]
_, l1, l2, E1, E2, Qf, _, _ = M.act
P_act = (l1 * Y[-2] * E1 + l2 * Y[-1] * E2) / Qf
P_heat = ((1 - M.g_a.sum() - R * (E1 + E2) / Qf) * n + H.sum(axis=0) + P_act) * Pf0
r = Report()
r.line(f"Phases of the slow LOF (exponential tau = {tau_slow:.0f} s, 12 MW, scram)")
r.kv("trip (pump flow 0.85)", t_trip, ".3f", "s")
r.kv("reactivity insertion starts", t_trip + M.scram_delay, ".3f", "s")
i1 = int(np.argmax(Tf[t < 20]))
r.kv("first fuel maximum (before the scram bites)", f"{Tf[i1]:.2f} C at {t[i1]:.2f} s")
k = np.where(W < 0)[0]
t_rev = float(t[k[0]]) if len(k) else math.nan
r.kv("core flow passes zero", t_rev, ".2f", "s")
sel = t > 20
i2 = int(np.argmax(np.where(sel, Tf, -1)))
r.kv("second fuel maximum", f"{Tf[i2]:.2f} C at {t[i2]:.2f} s")
j2 = int(np.argmax(np.where(sel, Tc, -1)))
r.kv("coolant-node maximum", f"{Tc[j2]:.2f} C at {t[j2]:.2f} s")
r.kv("outlet maximum 2 Tc - Tin", float(np.max(2 * Tc - M.Tin)), ".2f", "C")
r.kv("most negative core flow", float(W.min()), ".3f", "kg/s")
r.kv("core flow at 300 s", float(W[-1]), ".3f", "kg/s")
rows = []
for x in (2.0, 4.0, 5.0, 10.0, 30.0, 60.0, 80.0, 90.0, 100.0, 150.0, 300.0):
    j = int(np.argmin(abs(t - x)))
    rows.append([x, math.exp(-x / tau_slow), W[j] / M.W0, P_heat[j] / M.P_init, Tf[j], Tc[j]])
r.table(["t s", "pump c", "W/W0", "P/P_init", "Tf C", "Tc C"], rows,
        [".0f", ".4f", ".5f", ".5f", ".2f", ".2f"])
nc = c.Core().nc_steady(float(P_heat[-1]))
r.kv("steady NC at the 300 s power", nc["W"], ".3f", "kg/s")
r.save(c.out("l_lofphases"))
write_csv(c.csv("lof"), ["t", "W_rel", "P_rel", "Tf", "Tc"],
          [[a, b / M.W0, p / M.P_init, e, f] for a, b, p, e, f in
           zip(t[::5], W[::5], P_heat[::5], Tf[::5], Tc[::5])])
