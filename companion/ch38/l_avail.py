"""Lesson d-avail: availability of a repairable unit from MTBF and MTTR; the
two-state transient; Chapter 5's cyclotron chain as the worked link; an
event simulation as a check (same model, simulated)."""
import math
import numpy as np
import common as c
import model as m
from homayoun import data
from homayoun.report import Report

r = Report()
mtbf = data.reg("ram.cyclotron_mtbf_d")
mttr = data.reg("ram.cyclotron_mttr_d")[1]
A = m.avail_ss(mtbf, mttr)
r.line("Chapter 5 on-site chain read by name (ram.cyclotron_*)")
r.kv("MTBF", mtbf, ".0f", "working days")
r.kv("MTTR (central)", mttr, ".1f", "working days")
r.kv("A = MTBF/(MTBF+MTTR)", A, ".5f")
r.kv("Chapter 5 model availability_from_mtbf", c.m5.availability_from_mtbf(mtbf, mttr), ".5f")
r.kv("days lost per 250 working days", (1 - A) * 250, ".2f")
r.line()
lam, mu = 1 / mtbf, 1 / mttr
rows = [[x, float(m.two_state_unavail(x, lam, mu)),
         m.two_state_unavail_mean(x, lam, mu)] for x in (1, 5, 20, 40, 100, 250)]
r.table(["t d", "u(t)", "mean u over [0,t]"], rows, [".0f", ".5f", ".5f"])
r.kv("limit lam/(lam+mu)", lam / (lam + mu), ".5f")
r.line()
# simulation: n units over 250 working days
n = 4000
mean, se = m.simulate_downtime(lam, mu, 250.0, n, c.rng(1))
ex = m.two_state_unavail_mean(250.0, lam, mu)
r.line(f"simulation of {n} units, alternating exponential up/down, 250 d")
r.kv("simulated mean down fraction", mean, ".5f")
r.kv("standard error of that mean", se, ".5f")
r.kv("analytic time-average (same model)", ex, ".5f")
r.kv("difference in standard errors", (mean - ex) / se, ".2f")
c.publish(avail_ours=A, avail_ch5=c.m5.availability_from_mtbf(mtbf, mttr))
r.save(c.out("l_avail"))
