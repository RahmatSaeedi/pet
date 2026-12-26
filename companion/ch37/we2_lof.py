"""WE 37-2 (N): loss of flow, semi-analytic. The coolant rise across the
core is P/(W cp); after the shutdown P is the decay power, so the rise
returns to its initial value when the decay-power fraction equals the flow
fraction. Hand route: solve decay(t) = exp(-t/tau) (Chapter 22's ratio and
the exponential flow), against the ODE model (momentum, heat capacity,
fuel-coolant lag, feedback)."""
import math

import numpy as np
from scipy import optimize

import common as c
import scen as s
from homayoun.report import Report

r = Report()
r.line("WE 37-2: when does the coolant rise return to its full-power value?")
r.line("root of  P_decay(t)/P_0 = exp(-t/tau)  against the ODE model")
rows = []
for tau in (1.0, 10.0, 25.0, 60.0):
    f = lambda t, tau=tau: float(s.decay_ratio(t)[0]) - math.exp(-t / tau)  # noqa: E731
    # the last sign change: the decay fraction falls slowly, the flow fast
    ts = np.geomspace(2.0, 600.0, 400)
    v = np.array([f(x) for x in ts])
    k = np.where((v[:-1] < 0) & (v[1:] >= 0))[0]
    t_hand = optimize.brentq(f, ts[k[0]], ts[k[0] + 1]) if len(k) else math.nan
    x = s.lof(tau=tau, t_end=400.0, n2=4000)
    rows.append([tau, t_hand, x["t2"], x["rev"], x["Tf2"] - x["Tf1"]])
r.table(["tau s", "hand root s", "model 2nd peak s", "model W=0 s",
         "2nd-1st K"], rows, [".1f", ".1f", ".1f", ".1f", ".2f"])
r.line("(hand root: algebra on two curves; model: momentum balance, heat")
r.line(" capacity, buoyancy and feedback; the roots land within seconds)")
r.line()
x = s.lof(tau=25.0)
r.kv("trip time, tau 25 s", x["trip"], ".3f", "s")
r.kv("hand trip time  tau ln(1/0.85)", 25.0 * math.log(1 / 0.85), ".3f", "s")
r.save(c.out("we2_lof"))
