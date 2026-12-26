"""Lesson d-spur: the spurious-trip rate of a voted group against an
event-driven simulation. EXAGGERATED inputs (lam_s 1e-3 /h, repair 20 h) so
that the simulation sees thousands of trips; the formula is the same one the
chapter uses with the register inputs."""
import numpy as np

import common as c
import model as m
from homayoun.report import Report

LS, MT = 1.0e-3, 20.0
T_END, NREP, SEED = 2.0e5, 300, 5301
rng = np.random.default_rng(SEED)
r = Report()
r.line("exaggerated test inputs: lambda_S = 1e-3 /h, repair 20 h")
r.kv("stationary tripped probability p", m.tripped_fraction(LS, MT), ".6f")
r.kv("replications x hours each", f"{NREP} x {T_END:.0e}", "")
r.line()
rows = []
res = {}
for name, n, k in (("1oo2", 2, 1), ("2oo2", 2, 2), ("2oo3", 3, 2),
                   ("2oo4", 4, 2), ("3oo4", 4, 3)):
    ex = m.spurious_rate(LS, MT, n, k)
    ap = m.spurious_rate_approx(LS, MT, n, k)
    sim, se = m.simulate_spurious(LS, MT, n, k, T_END, rng, NREP)
    rows.append([name, ex, ap, sim, se, (sim - ex) / se])
    res[name] = (ex, ap, sim, se)
r.table(["koon", "exact", "leading", "simulated", "se(sim)", "(sim-ex)/se"],
        rows, ["", ".4e", ".4e", ".4e", ".2e", "+.2f"], [6, 10, 10, 10, 9, 11])
r.line()
r.line("se is the standard error of the simulated rate over the replications;")
r.line("the 'exact' column is a formula and carries no sampling error.")
r.kv("leading / exact for 2oo3 (p = 0.0196)", res["2oo3"][1] / res["2oo3"][0], ".4f")
r.save(c.out("l_spur"))
c.publish(spur_sim_2oo3=res["2oo3"][2], spur_ex_2oo3=res["2oo3"][0], spur_se_2oo3=res["2oo3"][3])
