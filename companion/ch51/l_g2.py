"""Lessons g-ccf, g-damper, g-trip: common-cause failure, isolation dampers, loss of supply or extract."""
import math

import common as c
import model as m
from homayoun.report import Report

IS, CH, HL, OP, NET = c.R("isolation"), c.R("chain"), c.R("hall"), c.R("opening"), c.R("network")
Q = IS["p_close_fail"]
beta = IS["ccf_beta"]

# ------------------------------------------------------------------ g-ccf
r = Report()
r.kv("failure probability of one train on demand Q", Q, ".3e")
r.kv("beta factor", beta, ".3f")
r.kv("independent part (1-beta) Q", (1 - beta) * Q, ".4e")
r.kv("common part beta Q", beta * Q, ".4e")
r.line()
r.line("n identical trains in parallel, system fails only if ALL fail:")
res = {}
for n in (1, 2, 3, 4):
    ind = ((1 - beta) * Q) ** n
    ccf = beta * Q if n > 1 else 0.0
    tot = ind + ccf if n > 1 else Q
    naive = Q ** n
    res[n] = tot
    r.line(f"  n={n}: Q^n {naive:9.3e} beta {tot:9.3e} ratio {tot / naive:8.1f} ccf {ccf / tot:6.4f}")
r.kv("ratio n=2 over n=3 (value of the third train)", res[2] / res[3], ".5f")
r.kv("floor beta Q", beta * Q, ".3e")
r.line()
r.line("sensitivity to beta, n = 2:")
for b in (0.0, 0.02, 0.05, 0.1, 0.2, 0.5):
    tot = ((1 - b) * Q) ** 2 + b * Q
    r.line(f"  beta {b:5.2f}: system {tot:10.4e}  ratio to Q^2 {tot / Q ** 2:9.2f}")
r.line()
b_div = 0.02
r.kv("diverse pair (beta = 0.02): system", ((1 - b_div) * Q) ** 2 + b_div * Q, ".4e")
r.kv("gain of diversity over identical pair", res[2] / (((1 - b_div) * Q) ** 2 + b_div * Q), ".3f")
r.save(c.out("l_g_ccf"))
c.publish(ccf_Q2=res[2], ccf_Q3=res[3], ccf_ratio=res[2] / Q ** 2)

# ------------------------------------------------------------------ g-damper
r = Report()
n_leak = HL["leak_exponent"]
q_open_m3h = 3600.0 * c.V()["drop_q"]
leak1 = IS["leak_closed_m3_h"]
leak2 = leak1 * 2.0 ** (-n_leak)
P_both_ind = Q ** 2
P_both_ccf = ((1 - beta) * Q) ** 2 + beta * Q
r.kv("open duct flow (operating point of the fan lesson)", q_open_m3h, ".1f", "m3/h")
r.kv("closed-damper leak at the reference pressure, one damper", leak1, ".3f", "m3/h")
r.kv("leak exponent n", n_leak, ".3f")
r.kv("two leaky dampers in series: leak", leak2, ".4f", "m3/h")
r.kv("ratio series over single 2^(-n)", leak2 / leak1, ".5f")
r.kv("if the leaks were independent and added in the ratio 1/2", leak1 / 2, ".4f", "m3/h")
r.line()
r.kv("both fail to close, independent", P_both_ind, ".3e")
r.kv("both fail to close, beta model", P_both_ccf, ".4e")
r.kv("expected open flow on demand, independent", P_both_ind * q_open_m3h, ".4f", "m3/h")
r.kv("expected open flow on demand, beta model", P_both_ccf * q_open_m3h, ".4f", "m3/h")
r.kv("expected total, independent (open part + closed leak)", P_both_ind * q_open_m3h + (1 - P_both_ind) * leak2, ".4f", "m3/h")
r.kv("expected total, beta model", P_both_ccf * q_open_m3h + (1 - P_both_ccf) * leak2, ".4f", "m3/h")
r.kv("share of the open part, beta model", P_both_ccf * q_open_m3h / (P_both_ccf * q_open_m3h + (1 - P_both_ccf) * leak2), ".4f")
# three dampers: leak and failure
for nd in (1, 2, 3):
    lk = leak1 * nd ** (-n_leak)
    Pf = ((1 - beta) * Q) ** nd + (beta * Q if nd > 1 else 0.0) if nd > 1 else Q
    r.line(f"  {nd} damper(s): leak {lk:7.4f} m3/h, P(all fail) {Pf:9.3e}, open {Pf * q_open_m3h:8.4f}")
r.save(c.out("l_g_damper"))
c.publish(damp_leak2=leak2, damp_Pccf=P_both_ccf, damp_exp_open=P_both_ccf * q_open_m3h)

# ------------------------------------------------------------------ g-trip
r = Report()
p0, f0, res0 = m.solve_cascade(NET, OP["Cd"], OP["rho_air_kg_m3"])


def show(tag, net, x0):
    p, f, rs = m.solve_cascade(net, OP["Cd"], OP["rho_air_kg_m3"], x0)
    r.line(f"{tag}")
    r.line(f"  p corridor, lab, cell {p[0]:8.3f} {p[1]:8.3f} {p[2]:8.3f} Pa")
    r.line(f"  residual {max(abs(x) for x in rs):.1e} m3/s")
    r.line(f"  corridor>lab {f['cl']:8.4f}  lab>cell {f['lh']:8.4f}  m3/s")
    r.line(f"  cell>out {f['h0']:8.4f} lab>out {f['l0']:8.4f} corr>out {f['c0']:8.4f}")
    return p, f


show("design", NET, (2.0, -5.0, -10.0))
n1 = dict(NET); n1["extract_lab_m3_s"] = 0.0; n1["extract_cell_m3_s"] = 0.0
pB, fB = show("both extract fans lost, supply continues", n1, (5.0, 5.0, 5.0))
n2 = dict(NET); n2["supply_corridor_m3_s"] = 0.0
pC, fC = show("supply lost, extract continues", n2, (-2.0, -5.0, -10.0))
n3 = dict(NET); n3["extract_cell_m3_s"] = 0.0
pD, fD = show("only the cell extract lost", n3, (3.0, 1.0, 1.0))
r.line()
r.line("partial loss: both extract flows multiplied by f, supply unchanged:")
guess = (2.0, -5.0, -10.0)
frows = {}
for fe in (1.0, 0.95, 0.9, 0.8, 0.6, 0.4, 0.2, 0.0):
    nn = dict(NET); nn["extract_lab_m3_s"] = NET["extract_lab_m3_s"] * fe; nn["extract_cell_m3_s"] = NET["extract_cell_m3_s"] * fe
    pp, ff, _ = m.solve_cascade(nn, OP["Cd"], OP["rho_air_kg_m3"], guess)
    guess = tuple(pp)
    frows[fe] = (pp, ff)
    r.line(f"  f {fe:4.2f}: p lab {pp[1]:8.3f} cell {pp[2]:8.3f} Pa, cell>out {ff['h0']:8.4f}")


def cellp(fe):
    nn = dict(NET); nn["extract_lab_m3_s"] = NET["extract_lab_m3_s"] * fe; nn["extract_cell_m3_s"] = NET["extract_cell_m3_s"] * fe
    return m.solve_cascade(nn, OP["Cd"], OP["rho_air_kg_m3"], (0.0, -1.0, -1.0))[0][2]


lo, hi = 0.0, 1.0   # cell pressure positive at lo, negative at hi
for _ in range(60):
    mid = 0.5 * (lo + hi)
    if cellp(mid) > 0:
        lo = mid
    else:
        hi = mid
r.kv("extract fraction at which the cell pressure crosses zero", 0.5 * (lo + hi), ".5f")
r.kv("same fraction expressed as total extract over supply", 0.5 * (lo + hi) * (NET["extract_lab_m3_s"] + NET["extract_cell_m3_s"]) / NET["supply_corridor_m3_s"], ".5f")
r.kv("design total extract over supply", (NET["extract_lab_m3_s"] + NET["extract_cell_m3_s"]) / NET["supply_corridor_m3_s"], ".5f")
fx = 0.5 * (lo + hi)
r.line()
r.kv("cell pressure change on loss of extract", pB[2] - p0[2], ".3f", "Pa")
r.kv("cell outflow to outside on loss of extract", fB["h0"], ".4f", "m3/s")
r.kv("lab to cell flow on loss of extract (negative = reversed)", fB["lh"], ".4f", "m3/s")
r.kv("cell outflow to outside, design", f0["h0"], ".4f", "m3/s")
r.kv("sign of the cell pressure when supply is lost", pC[2], ".3f", "Pa")
r.save(c.out("l_g_trip"))
c.publish(trip_f_cross=fx, trip_cell_p_extract=pB[2], trip_cell_p_supply=pC[2], trip_cell_out=fB["h0"], trip_cellonly_p=pD[2])
