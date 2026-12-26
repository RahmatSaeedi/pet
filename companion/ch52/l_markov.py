"""Lesson g-markov: blackout probability after loss of off-site power, three routes."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

r = Report()
ps, rec, ie = c.PSA, c.REC, c.IE
q, lam = ps["edg_fts"], ps["edg_ftr_per_h"]
tau, T = rec["offsite_tau_h"], c.TESTING["mission_h"]
# [start: solve]
P_closed = m.blackout_prob_given_loop(q, lam, T, tau)
P_markov = m.blackout_markov(q, lam, 1.0 / tau, T)
rng = np.random.default_rng(5252)
n = 2_000_000
grid_back = rng.exponential(tau, n)
dg_fail = rng.random(n) < q
run_fail = rng.exponential(1.0 / lam, n)
down_at_T = (grid_back > T) & (dg_fail | (run_fail < T))
P_mc = down_at_T.mean()
se = math.sqrt(P_mc * (1 - P_mc) / n)
# [end: solve]
r.kv("closed form", P_closed, ".4e")
r.kv("Markov chain (3 states, exponentials)", P_markov, ".4e")
r.kv("Monte Carlo", P_mc, ".4e")
r.kv("MC standard error of that estimator", se, ".2e")
r.kv("histories", n, ",d")
r.kv("MC minus closed, in standard errors", (P_mc - P_closed) / se, "+.2f")
r.line()
r.kv("P(grid still down at 24 h)", math.exp(-T / tau), ".3e")
r.kv("P(diesel down at 24 h)", q + (1 - q) * (1 - math.exp(-lam * T)), ".3e")
r.line()
f1 = ie["loop_per_a"] * P_closed
P2 = m.blackout_prob_given_loop(q, lam, T, tau, 2, c.BETA5)
r.kv("blackout frequency, one diesel", f1, ".3e", "per a")
r.kv("blackout probability, two diesels, beta 0.10", P2, ".3e")
r.kv("blackout frequency, two diesels", ie["loop_per_a"] * P2, ".3e", "per a")
life = c.TML["life_a"]
r.kv("expected loss events in 30 a", ie["loop_per_a"] * life, ".1f")
r.kv("P(at least one in 30 a)", 1 - math.exp(-ie["loop_per_a"] * life), ".4f")
r.line()
lam_sb, t_d = ps["sensor_per_h"], c.TESTING["test_downtime_h"]
T_opt = math.sqrt(2 * t_d / lam_sb)
r.kv("optimal test interval sqrt(2 t_d / lam)", T_opt, ".1f", "h")
r.kv("Chapter 38's published value", c.read_key(38, "standby.test_interval_opt_h"), ".1f", "h")
r.kv("mean unavailability at that interval", m.standby_unavail_exact(lam_sb, T_opt) + t_d / T_opt, ".3e")
r.kv("small-argument form lam T / 2 + t_d / T", lam_sb * T_opt / 2 + t_d / T_opt, ".3e")
r.line()
r.line("hand figures of the lesson, recomputed here")
r.kv("histories that ended in a blackout", P_mc * n, ".0f")
r.kv("relative standard error of the estimate", 1 / math.sqrt(P_mc * n) * 100, ".1f", "%")
r.kv("histories for 1 % at the closed-form value", 1 / (0.01 ** 2 * P_closed), ".2e")
r.save(c.out("l_markov"))
