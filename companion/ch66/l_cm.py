r"""Lesson f-cm: condition monitoring of a degrading unit (A-1305): drift plus noise, first passage to a failure
level, an alert level on noisy periodic measurements.  Raw strings only."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
C = c.CM
D, nu, sw, sm = C["threshold"], C["drift_per_d"], C["process_sd"], C["meas_sd"]
N = int(C["n_paths"])
dt = 0.5
T_MAX = 900.0
nstep = int(T_MAX / dt)
rng = np.random.default_rng(int(C["mc_seed"]))
r = Report()
r.line("A wear index X(t) = nu t + sw W(t); failure when X reaches D (A-1305)")
r.kv("failure level D", D, ".1f")
r.kv("drift nu", nu, ".3f", "per d")
r.kv("process sd sw", sw, ".2f", "per sqrt(d)")
r.kv("measurement sd", sm, ".2f")
mean_f, var_f = m.fpt_mean_var(D, nu, sw)
r.kv("first passage mean D/nu", mean_f, ".1f", "d")
r.kv("first passage variance D sw^2/nu^3", var_f, ".1f", "d^2")
r.kv("first passage sd", math.sqrt(var_f), ".2f", "d")
r.kv("coefficient of variation", math.sqrt(var_f) / mean_f, ".4f")
r.line()
# [start: paths]
def paths(n, drift, rng):
    steps = drift * dt + sw * math.sqrt(dt) * rng.standard_normal((n, nstep))
    return np.cumsum(steps, axis=1)               # X at t = dt, 2 dt, ...
# [end: paths]
X = paths(N, nu, rng)
shift = 0.5826 * sw * math.sqrt(dt)               # discrete monitoring misses crossings
hit = X >= D - shift
fail_idx = np.where(hit.any(axis=1), hit.argmax(axis=1), nstep - 1)
Tf = (fail_idx + 1) * dt
ok = hit.any(axis=1)
Tm = Tf[ok]
n = len(Tm)
mean_s, sd_s = Tm.mean(), Tm.std(ddof=1)
kap = float(((Tm - Tm.mean()) ** 4).mean() / Tm.var() ** 2 - 3.0)
se_mean = sd_s / math.sqrt(n)
se_sd = sd_s * math.sqrt((kap + 2.0) / (4.0 * n))
r.line("Simulation of first passage, %d paths, step %.1f d, barrier lowered by %.3f" % (N, dt, shift))
r.kv("paths that reached D within %.0f d" % T_MAX, n)
r.kv("simulated mean", mean_s, ".2f", "d")
r.kv("se of the mean  sd/sqrt(n)", se_mean, ".2f", "d")
r.kv("formula mean D/nu", mean_f, ".2f", "d")
r.kv("difference / se", (mean_s - mean_f) / se_mean, ".2f")
r.kv("simulated sd", sd_s, ".2f", "d")
r.kv("excess kurtosis of T", kap, ".3f")
r.kv("se of the sd  sd sqrt((k+2)/(4n))", se_sd, ".2f", "d")
r.kv("normal-theory se sd/sqrt(2(n-1))", sd_s / math.sqrt(2 * (n - 1)), ".2f", "d")
r.kv("formula sd", math.sqrt(var_f), ".2f", "d")
r.kv("difference / se (kurtosis form)", (sd_s - math.sqrt(var_f)) / se_sd, ".2f")
r.line()
r.line("Alert on the first noisy reading >= a; readings every tau days")
Y_noise = rng.standard_normal(X.shape) * sm
rows = []
store = {}
for tau in C["tau_d"]:
    stride = int(tau / dt)
    idx = np.arange(stride - 1, nstep, stride)
    Y = X[:, idx] + Y_noise[:, idx]
    times = (idx + 1) * dt
    for a in C["alerts"]:
        al = Y >= a
        has = al.any(axis=1)
        t_al = np.where(has, times[al.argmax(axis=1)], np.inf)
        before = ok & (t_al < Tf)
        lead = (Tf - t_al)[before]
        p_alert = before.sum() / N
        p_miss = 1 - p_alert
        nm = len(times[times <= 365.0])
        p_false = 1 - (0.5 * (1 + math.erf(a / (sm * math.sqrt(2))))) ** nm
        rows.append([tau, a, p_alert, p_miss, lead.mean(), lead.std(ddof=1) / math.sqrt(len(lead)), p_false])
        store[(tau, a)] = (p_alert, lead.mean(), p_false)
r.table(["tau d", "a", "P(alert first)", "P(missed)", "mean lead d", "se lead", "false alert/a"], rows,
        [".0f", ".1f", ".4f", ".4f", ".1f", ".2f", ".4f"])
r.kv("paths", N)
r.kv("se of a probability p  sqrt(p(1-p)/N) at p=0.9", math.sqrt(0.9 * 0.1 / N), ".4f")
if MAIN:
    r.save(c.out("l_cm"))
c.publish(cm_fpt_mean=mean_f, cm_fpt_var=var_f, cm_sim_mean=mean_s, cm_sim_se=se_mean, cm_sim_sd=sd_s,
          cm_sim_sd_se=se_sd, cm_kurt=kap, cm_n=n, cm_p_alert_14_6=store[(14.0, 6.0)][0],
          cm_lead_14_6=store[(14.0, 6.0)][1], cm_false_14_4=store[(14.0, 4.0)][2])
