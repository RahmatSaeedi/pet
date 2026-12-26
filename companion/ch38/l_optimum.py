"""Lesson d-optimum: the test interval that minimises the mean unavailability
lam T/2 + t_test/T (+ lam MTTR), and how flat the minimum is."""
import numpy as np
import common as c
import model as m
from homayoun.report import Report, write_csv

lam, tt = c.C["sensor_per_h"], c.TST["test_downtime_h"]
mttr = c.TST["mttr_h"]
T0 = m.t_opt(lam, tt)
u0 = m.u_standby(lam, T0, tt, mttr)

r = Report()
r.line(f"lam = {lam:g} /h; test downtime = {tt} h; MTTR = {mttr} h")
r.kv("optimal interval T* = sqrt(2 t_test/lam)", T0, ".0f", "h")
r.kv("  in days", T0 / 24, ".1f")
r.kv("minimum  U = sqrt(2 lam t_test) + lam MTTR", u0, ".4e")
r.kv("  hidden part lam T*/2", lam * T0 / 2, ".4e")
r.kv("  test part   t_test/T*", tt / T0, ".4e")
r.line()
rows = []
for f in (0.25, 0.5, 1.0, 2.0, 4.0):
    T = f * T0
    rows.append([f, T, m.u_standby(lam, T, tt, mttr), m.u_standby(lam, T, tt, mttr) / u0])
r.table(["T/T*", "T h", "U", "U/U*"], rows, [".2f", ".0f", ".4e", ".3f"])
r.line()
r.line("effect of the test downtime and of the failure rate on T*")
rows = []
for lm in (0.5, 1.0, 2.0, 4.0):
    for tdt in (0.25, 0.5, 1.0):
        rows.append([lm * lam, tdt, m.t_opt(lm * lam, tdt)])
r.table(["lam /h", "t_test h", "T* h"], rows, [".1e", ".2f", ".0f"])
r.save(c.out("l_optimum"))
Ts = np.logspace(1, 4.2, 120)
write_csv("diagrams/data/ch38-optimum.csv", ["T", "hidden", "test", "total"],
          [[x, lam * x / 2, tt / x, lam * x / 2 + tt / x] for x in Ts])
