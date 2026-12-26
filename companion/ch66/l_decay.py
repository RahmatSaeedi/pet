r"""Lesson l-decay: skill decay and the refresher interval (A-1312).  First-order forgetting P(t) = P0 exp(-t/tau).
The time constants are teaching values (tag c): no study of any plant crew is read.  Raw strings only."""
import math

import common as c
import model as m
from homayoun.report import Report

MAIN = __name__ == "__main__"
c.WRITE = MAIN
SK = c.SK
tau, P0, fl, g = SK["tau_d"], SK["p0"], SK["floor"], SK["drill_gain"]
r = Report()
r.line("Skill decay with no practice (A-1312, teaching values)")
r.kv("proficiency just after a drill  P0", P0, ".2f")
r.kv("lowest acceptable proficiency", fl, ".2f")
r.kv("recovery fraction of a drill", g, ".2f")
r.line()
# [start: refresh]
def refresher(P0, floor, tau):
    """time for P0 exp(-t/tau) to fall to the floor."""
    return tau * math.log(P0 / floor)
# [end: refresh]
rows = []
for k, t in tau.items():
    T = refresher(P0, fl, t)
    assert abs(T - m.refresher_interval(P0, fl, t)) < 1e-12
    mean_p = P0 * t * (1 - math.exp(-T / t)) / T
    rows.append([k, t, m.forget(P0, t, 90.0), m.forget(P0, t, 365.0), T, 365.25 / T, mean_p])
r.table(["task type", "tau d", "P at 90 d", "P at 365 d", "refresh d", "drills/a", "mean P"], rows,
        ["", ".0f", ".4f", ".4f", ".1f", ".2f", ".4f"])
r.line()
r.line("Annual drilling effort for one crew of 3, one drill takes 0.5 day")
for k, t in tau.items():
    T = refresher(P0, fl, t)
    r.kv(k, 3 * 0.5 * 365.25 / T, ".2f", "person-days per year")
r.line()
r.line("Interval when the floor rises or the time constant is mis-estimated")
rows = []
for f_ in (0.60, 0.70, 0.80, 0.85, 0.90):
    rows.append([f_] + [refresher(P0, f_, t) for t in tau.values()])
r.table(["floor"] + list(tau.keys()), rows, [".2f", ".1f", ".1f", ".1f"])
rows = []
for scale in (0.5, 0.75, 1.0, 1.5, 2.0):
    t = tau["rare"]
    T_plan = refresher(P0, fl, t)
    real = m.forget(P0, t * scale, T_plan)
    rows.append([scale, t * scale, T_plan, real, real >= fl])
r.line("Rare-task interval planned with tau = %.0f d, true tau scaled:" % tau["rare"])
r.table(["scale", "true tau d", "planned T d", "P at T", "above floor"], rows, [".2f", ".0f", ".1f", ".4f", ""])
r.line()
r.line("A partial recovery: each drill restores a fraction %.2f of the loss" % g)
P = P0
T = refresher(P0, fl, tau["rare"])
seq = []
for i in range(5):
    P = P * math.exp(-T / tau["rare"])
    seq.append(P)
    P = P + g * (P0 - P)
rows = [[i + 1, seq[i]] for i in range(5)]
r.table(["drill", "P before it"], rows, [".0f", ".5f"])
# fixed point of Q -> (Q + g (P0 - Q)) exp(-T/tau)
x = math.exp(-T / tau["rare"])
Q = g * P0 * x / (1 - (1 - g) * x)
r.kv("fixed point of P before the drill", Q, ".5f")
if MAIN:
    r.save(c.out("l_decay"))
c.publish(decay_T_rare=refresher(P0, fl, tau["rare"]), decay_T_routine=refresher(P0, fl, tau["routine"]),
          decay_T_emerg=refresher(P0, fl, tau["emergency"]), decay_fixed_point=Q)
