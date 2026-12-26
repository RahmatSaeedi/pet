"""Numbers that the lessons work out by hand: the open door with and without a net flow, the airlock, the steps of
trial and correction, the unequal pair of fans, the cell fan against the node, sealing the cell, loss by parts,
the coasting fans with their own curves, the probe behind a small leak, and the cyclotron vault."""
import math

from scipy.optimize import brentq

import common as c
import fans as fn
import model as m
from homayoun.report import Report

NET, SH, OP = c.R("network"), c.R("shared"), c.R("opening")
Cd, rho, g = OP["Cd"], OP["rho_air_kg_m3"], OP["g"]
lab, cell, new, k = fn.base_fans(c.R)
Q = lambda A, dp: m.orifice_Q(A, dp, Cd, rho)   # noqa: E731
pub = {}

# ---- open door
r = Report()
A, H = OP["door_area_m2"], OP["door_height_m"]
gp = g * OP["dT_door_K"] / OP["T_air_K"]
ex = Cd * A / 3 * math.sqrt(gp * H)
stop = 2 / 3 * Cd * A * math.sqrt(2 * gp * H)
W = A / H
upper = lambda z: Cd * W * 2 / 3 * math.sqrt(2 * gp) * (H - z) ** 1.5   # noqa: E731  warm air out above the neutral level z
lower = lambda z: Cd * W * 2 / 3 * math.sqrt(2 * gp) * z ** 1.5         # noqa: E731
p2, f2, _ = m.solve_cascade(dict(NET, A_corr_lab_m2=2.0), Cd, rho)
net_in = f2["cl"]
z = brentq(lambda z: lower(z) - upper(z) - net_in, H / 2, H)
r.kv("exchange each way, no net flow", ex, ".4f", "m3/s")
r.kv("net flow that just stops it, (2/3) Cd A sqrt(2 g'H)", stop, ".4f", "m3/s")
r.kv("the same as a mean speed", stop / A, ".4f", "m/s")
r.kv("net flow of the network through the open door", net_in, ".4f", "m3/s")
r.kv("neutral level with that net flow", z, ".3f", "m")
r.kv("warm air still leaving the laboratory", upper(z), ".4f", "m3/s")
r.kv("  in ten seconds", 10 * upper(z), ".2f", "m3")
r.kv("door open: laboratory above outside", p2[1], ".3f", "Pa")
r.kv("door open: laboratory air through its outer gap", f2["l0"] * 1e3, ".2f", "L/s")
q1 = Q(0.02, 10.0)
r.kv("one closed-door gap of 0.02 m2 at 10 Pa", q1, ".4f", "m3/s"); r.kv("stopping flow over that gap flow", stop / q1, ".2f")
r.kv("hatch of 0.1 m2 at 10 Pa", Q(0.1, 10.0), ".3f", "m3/s")
r.line("--- airlock of 6 m3, one door after the other")
for t in (10.0, 60.0):
    y = 1 - math.exp(-ex * t / 6)
    r.line(f"  {t:3.0f} s: concentration {y:.4f}, passed {6 * y * y:.3f} m3, one door {ex * t:.3f}, ratio {6 * y * y / (ex * t):.3f}")
r.line("--- corridor pressure with the laboratory at -5 Pa")
for x in (0.0, 2.0, 3.0, 3.1):
    a, b = Q(0.06, x + 5), Q(0.05, x)
    r.line(f"  x {x:4.1f}: to lab {a:.4f}, to outside {b:.4f}, balance {0.2 - a - b:+.4f}")
r.kv("laboratory at -5.31: from corridor", Q(.06, 8.39), ".4f"); r.kv("  from outside", Q(.02, 5.31), ".4f"); r.kv("  to the cell", Q(.03, 4.69), ".4f")
for nm, share in (("half", .5), ("closed", 1e-9), ("double", 2.0)):
    p = m.solve_cascade(dict(NET, A_cell_out_m2=NET["A_cell_out_m2"] * share), Cd, rho)[0]
    r.line(f"  outer gap of the cell {nm:>6s}: cell {p[2]:7.2f} Pa")
fl = m.solve_cascade(NET, Cd, rho)[1]
inn = fl["cl"] - fl["l0"]
r.kv("air into the laboratory", inn, ".4f", "m3/s"); r.kv("time constant of the laboratory", 120 / inn, ".0f", "s")
w = c.R("we51")
xc = brentq(lambda x: w["net_supply_m3_s"] - Q(.06, x + 5) - Q(.05, x), 0, 50)
r.kv("example 2: first corridor value, laboratory at -5", xc, ".2f", "Pa")
r.save(c.out("l_d_door"))
pub.update(door_ex=ex, door_stop=stop, door_stop_v=stop / A, door_out_net=upper(z), door_gap_ratio=stop / q1, lab_tau=120 / inn)

# ---- fans
r = Report()
r.line("--- unequal pair without rooms, guess of the node pressure")
for pJ in (100.0, 143.0):
    qa = brentq(lambda q: 200 - 5000 * q * q - 300 * q - pJ, 0, 1); qb = brentq(lambda q: 500 * (1 - (q / .3) ** 2) - 300 * q - pJ, 0, 1)
    r.line(f"  guess {pJ:5.0f}: {qa:.4f} {qb:.4f}, the duct asks for {k * (qa + qb) ** 2:.1f} Pa")
r.line("--- the cell fan against the node")
for nm, fs in (("before", [lab, cell]), ("after", [lab, cell, new])):
    p, q, f, pJ = fn.solve(NET, fs, k, Cd, rho)
    r.line(f"  {nm:>6s}: node {pJ:.2f}, cell {p['h']:.2f}, difference {pJ - p['h']:.2f}")
    r.line(f"          fan {fn.rise(cell, q[1]):.2f}, filter {cell['a'] * q[1]:.2f}, q {q[1]:.4f}")
r.kv("gap flow at 0.14 Pa", Q(.03, .139), ".4f", "m3/s")
r.line("--- both extracts keep a share of their flow, supply constant")
part = lambda s: m.solve_cascade(dict(NET, extract_lab_m3_s=.12 * s, extract_cell_m3_s=.06 * s), Cd, rho, (3., 1., 1.) if s < .5 else (2., -5., -10.))[0]   # noqa: E731
for s in (1.0, .8, .6, .4, 0.0):
    p = part(s)
    r.line(f"  {100 * s:3.0f} %: corridor {p[0]:6.2f}, laboratory {p[1]:6.2f}, cell {p[2]:6.2f}")
    pub[f"part{100 * s:.0f}_c"], pub[f"part{100 * s:.0f}_l"], pub[f"part{100 * s:.0f}_h"] = p
sl = brentq(lambda s: part(s)[1], .55, .75)
r.kv("share at which the laboratory reaches the outside pressure", sl, ".4f")
tau = SH["fan_tau_s"]
r.line("--- all slow down: exhausts on their curves, supply as speed")
for t in (0.0, 1.0, 2.0, 4.0, 6.0, 8.0, 10.0, 12.0):
    s = 1 / (1 + t / tau)
    p = fn.solve(NET, [dict(lab, s=s), dict(cell, s=s)], k, Cd, rho, supply=NET["supply_corridor_m3_s"] * s)[0]
    r.line(f"  {t:4.1f} s: {p['c']:7.3f} {p['l']:7.3f} {p['h']:7.3f}")
    pub[f"coast_t{t:.0f}"] = p["h"]
r.save(c.out("l_g_hand"))

# ---- probe behind a small leak; vault; beta part of the cloud
r = Report()
probe = c.R("intest")["flow_L_min"] * 1000 / 60
leak = 1e-5 * c.V()["drop_q"] * 1e6
P = 1e-3
seen = (leak + (probe - leak) * P) / probe
r.kv("probe flow", probe, ".1f", "cm3/s"); r.kv("leak of 1e-5 of the filter flow", leak, ".2f", "cm3/s")
r.kv("penetration the probe reads", seen, ".4f"); r.kv("over its neighbour", seen / P, ".1f")
AV = c.R("ar41_vault")
lam, n = c.V()["ar_lam"], AV["ach_per_h"] / 3600
Pv = c.hv(32, "ar41.production_rate.vault_air")
Cv = lam * Pv / (lam + n) / AV["V_vault_m3"]
r.kv("vault argon-41", Cv, ".3e", "Bq/m3"); r.kv("  released", Cv * AV["V_vault_m3"] * n, ".3e", "Bq/s")
r.kv("  over the hall value", Cv / c.V()["ar_C"], ".3f")
r.kv("hall, 2 changes: 1/(lambda+n)", 1 / (lam + 2 / 3600) / 60, ".1f", "min")
r.kv("nitrogen tank 1/(1+lambda t), 30 s", 1 / (1 + 30 * c.V()["n16_lam"]), ".3f")
for nm in ("F-18", "C-11"):
    r.kv(f"{nm}: one mixed tank, mean time 60 min", 1 / (1 + math.log(2) / c.half_life_s(nm) * 3600), ".3f")
r.kv("puff: time for 99 % at tau 60 s", 60 * math.log(100) / 60, ".2f", "min")
r.kv("sink airlock: gaps at 10 and 15 Pa together", 0.6 * 0.02 * (math.sqrt(20 / 1.2) + 5), ".4f", "m3/s")
r.kv("laboratory store at 5.43 Pa", 120e3 * 5.425 / 101325 / 1.4, ".2f", "litre")
r.kv("  at its own fan flow, 0.12 m3/s", 120 * 5.425 / 101325 / 1.4 / 0.12 * 1000, ".1f", "ms")
r.kv("cells at 10 Pa with one gap of 1 mm2", 2 * 3.6 * 10 / 101325 / 1.4 / (0.6e-6 * math.sqrt(20 / 1.2)), ".0f", "s")
for _P, _s in ((1e-6, 4.72), (1e-8, 0.0472), (1e-9, 0.00472)):      # 0.02 background counts per s
    r.kv(f"time for 10 % at P {_P:.0e}", 100 * (_s + 0.04) / _s ** 2, ".3e", "s")
r.kv("upper 95 % on net counts, 9 against 6", 3 + 1.645 * math.sqrt(15), ".2f")
r.save(c.out("l_i_hand"))
pub.update(probe_ratio=seen / P, vault_C=Cv, vault_rel=Cv * AV["V_vault_m3"] * n, trip_f_lab=sl)
c.publish(**pub)
