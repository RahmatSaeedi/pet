"""WE 52-3 (E): steady-state blackout probability from a four-state Markov chain, against the RBD product."""
import numpy as np

import common as c
import model as m
from homayoun.report import Report

W = c.R("we_inputs")["we3"]
ps, rec, ie, ts = c.PSA, c.REC, c.IE, c.TESTING
lam_g = ie["loop_per_a"] / W["T_year_h"]          # grid loss per hour
mu_g = 1.0 / rec["offsite_tau_h"]
q, lam_r = ps["edg_fts"], ps["edg_ftr_per_h"]
mu_d = 1.0 / ts["mttr_h"]
lam_sb = W["lam_sb_per_h"]
# [start: solve]
# states: 0 grid up, DG ready; 1 grid down, DG running;
#         2 blackout; 3 grid up, DG failed
Q = np.zeros((4, 4))
Q[0, 1] = lam_g * (1 - q); Q[0, 2] = lam_g * q; Q[0, 3] = lam_sb
Q[1, 0] = mu_g; Q[1, 2] = lam_r
Q[2, 0] = mu_g
Q[3, 0] = mu_d; Q[3, 2] = lam_g
for i in range(4):
    Q[i, i] = -Q[i].sum()
p = m.markov_steady_state(Q)
# [end: solve]
r = Report()
for i, nm in enumerate(["grid up, DG ready", "grid down, DG running", "blackout", "grid up, DG failed"]):
    r.kv(f"state {i}: {nm}", p[i], ".4e")
r.kv("sum of probabilities", p.sum(), ".10f")
q_grid = lam_g / mu_g
q_dg = q + lam_r / mu_g
approx = q_grid * (q_dg + lam_sb / mu_d)
r.kv("RBD-style product, grid x (DG + standby)", approx, ".4e")
r.kv("ratio Markov / product", p[2] / approx, ".4f")
r.kv("blackout hours per year, Markov", p[2] * W["T_year_h"], ".4f", "h/a")
r.kv("blackout events per year (rate into state 2)", p[0] * Q[0, 2] * W["T_year_h"] + p[1] * Q[1, 2] * W["T_year_h"] + p[3] * Q[3, 2] * W["T_year_h"], ".3e", "1/a")
r.kv("mean time in one blackout", 1.0 / mu_g, ".1f", "h")
r.save(c.out("we3"))
