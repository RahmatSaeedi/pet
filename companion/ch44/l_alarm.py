"""Lesson d-alarm: alarm arithmetic: Poisson flood probability, M/M/1 queue,
consequential-alarm branching, and the effect on operator response (Ch 38)."""
import math

import common as c
import model as m
from homayoun.chapters import load
from homayoun.report import Report

A = c.R("alarm")
m38 = load(38, "model")
r = Report()
lam0, lam1, s = A["lam_normal_per_h"], A["lam_upset_per_h"], A["service_s"]
kfl, wmin = A["flood_count"], A["flood_window_min"]
r.line("Poisson count in a window: P(N >= k)")
for lam_h in (lam0, 20.0, lam1, 120.0):
    mu_w = lam_h * wmin / 60.0
    r.line(f"  rate {lam_h:6.1f}/h -> mean {mu_w:5.2f} per {wmin:.0f} min; P(N>={kfl}) = {m.poisson_tail(mu_w, kfl):.5f}")
r.line()
r.line("single operator as an M/M/1 server, service time 45 s:")
mu_h = 3600.0 / s
r.kv("service rate mu", mu_h, ".1f", "/h")
r.line("lam /h   rho    Wq s    sojourn s  P(wait>60 s)  L alarms in system")
for lam in (6.0, 20.0, 40.0, 60.0, 70.0, 75.0):
    rho, mu = m.mm1(lam, s)
    wq = m.mm1_wq_s(lam, s)
    sj = wq + s
    pw = rho * math.exp(-(mu - lam) / 3600.0 * 60.0)
    L = rho / (1 - rho)
    r.line(f"{lam:6.1f} {rho:6.3f} {wq:7.1f} {sj:9.1f} {pw:11.4f} {L:12.2f}")
r.line("above mu = 80/h the queue has no steady state:")
for lam in (100.0, 120.0):
    r.line(f"  lam {lam:5.0f}/h: backlog grows {lam - mu_h:5.1f} alarms per hour")
r.line()
# simulation check of Wq: 20 replications, each its own seed (D-938: print the
# standard error of the estimator that is compared)
n = A["sim_n"]
reps = 20
per = n // reps
for lam in (20.0, 60.0):
    vals = [m.mm1_sim(lam, s, per, A["seed"] + k) for k in range(reps)]
    sim = sum(vals) / reps
    sd = math.sqrt(sum((x - sim) ** 2 for x in vals) / (reps - 1))
    se = sd / math.sqrt(reps)
    th = m.mm1_wq_s(lam, s)
    r.line(f"Lindley simulation, lam {lam:4.0f}/h, {reps} runs x {per} alarms:")
    r.kv("  mean wait simulated", sim, ".2f", "s")
    r.kv("  standard error of that mean", se, ".2f", "s")
    r.kv("  mean wait formula", th, ".2f", "s")
    r.kv("  (simulated - formula) / se", (sim - th) / se, ".2f")
    c.publish(**{f"alarm_wq_sim_{int(lam)}": sim, f"alarm_wq_th_{int(lam)}": th, f"alarm_wq_se_{int(lam)}": se})
r.line()
mb, q = A["branching_m"], A["suppress_q"]
r.line("consequential alarms: expected total per primary fault = 1/(1-m)")
for mm_ in (0.5, 0.8, 0.9, 0.95):
    r.line(f"  m={mm_:4.2f}: {m.branching_total(mm_):6.2f} alarms")
r.kv("m = 0.80 with half of consequential alarms suppressed", m.branching_total(mb * (1 - q)), ".3f")
r.kv("rate of primary faults that gives 60/h at m=0.80", lam1 / m.branching_total(mb), ".2f", "/h")
r.kv("same faults after suppression: alarm rate", lam1 / m.branching_total(mb) * m.branching_total(mb * (1 - q)), ".2f", "/h")
r.line()
r.line("effect on a 30 min response window (Chapter 38 lognormal model):")
med, sig, win = A["response_median_min"], A["response_sigma"], A["window_min"]
for lam in (6.0, 40.0, 60.0, 70.0):
    wq = m.mm1_wq_s(lam, s) / 60.0
    hep, pl = m38.hep_time(win, med + wq, sig, 1e-3)
    own = m.p_late(win, med + wq, sig)
    r.line(f"  lam {lam:5.1f}/h: median {med + wq:6.2f} min, P_late {pl:.5f}  (own {own:.5f})")
    c.publish(**{f"alarm_plate_{int(lam)}": pl})
    c.publish(**{f"alarm_own_{int(lam)}": own})
r.save(c.out("l_alarm"))
