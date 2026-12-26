"""Lessons d-network by hand, g-shared and g-trip: one room, two fans on one duct, a stopped fan, and the time you have."""
import math

import common as c
import fans as fn
import model as m
import textwrap

from homayoun.report import Report as _Report


class Report(_Report):
    def line(self, text=""):                   # long lines are folded at 78 columns
        for x in textwrap.wrap(text, 78, subsequent_indent="      ", replace_whitespace=False, drop_whitespace=False) or [""]:
            super().line(x)
        return self


NET, SH, OP = c.R("network"), c.R("shared"), c.R("opening")
lab, cell, new, k = fn.base_fans(c.R)
Cd, rho = OP["Cd"], OP["rho_air_kg_m3"]

r = Report()
r.line("--- ten pascals")
sheet = SH["sheet_g_m2"] * 1e-3 * 9.80665
r.kv("pressure of one paper sheet", sheet, ".4f", "Pa"); r.kv("sheets in 10 Pa", 10 / sheet, ".1f")
r.kv("water height of 10 Pa", 10 / (998 * 9.80665) * 1e3, ".3f", "mm"); r.kv("air height of 10 Pa", 10 / (rho * 9.80665), ".3f", "m")
r.kv("force of 10 Pa on a 2 m2 door", 20.0, ".0f", "N"); r.kv("10 Pa over atmospheric pressure", 10 / 101325, ".1e")
r.line("--- one room, extract 0.06, gap 0.03 to a room at 0 Pa, gap 0.004 to outside at 0 Pa")
A = 0.034
r.kv("pressure with both sides at zero", -0.6 * (0.06 / (Cd * A)) ** 2, ".3f", "Pa")
for p in (-9.0, -10.0, -11.0, -10.1):
    q1, q2 = m.orifice_Q(0.03, -5.425 - p), m.orifice_Q(0.004, -p)
    r.line(f"  cell p {p:6.2f}: from lab {q1:8.4f}, from outside {q2:8.4f}, sum {q1 + q2:8.4f}, minus 0.06 {q1 + q2 - 0.06:8.4f}")
r.line("--- trial and correction, three rooms")
pc, pl, ph = 0.0, -5.0, -10.0


def bal(pc, pl, ph):
    cl, lh = m.orifice_Q(0.06, pc - pl), m.orifice_Q(0.03, pl - ph)
    c0, l0, h0 = m.orifice_Q(0.05, pc), m.orifice_Q(0.02, pl), m.orifice_Q(0.004, ph)
    return 0.20 - cl - c0, cl - lh - l0 - 0.12, lh - h0 - 0.06


def one(fun, lo=-100.0, hi=100.0):            # room balance falls when its own pressure rises
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if fun(mid) > 0 else (lo, mid)
    return 0.5 * (lo + hi)


rows = [(0, pc, pl, ph) + bal(pc, pl, ph)]
for it in range(1, 13):
    pc = one(lambda x: bal(x, pl, ph)[0]); pl = one(lambda x: bal(pc, x, ph)[1]); ph = one(lambda x: bal(pc, pl, x)[2])
    rows.append((it, pc, pl, ph) + bal(pc, pl, ph))
for x in rows:
    r.line(f"  round {x[0]:2d}: p {x[1]:7.3f} {x[2]:7.3f} {x[3]:8.3f} | balance {x[4]:8.4f} {x[5]:8.4f} {x[6]:8.4f}")
r.line("--- doors")
for nm, key, a in (("corridor-lab door open 2 m2", "A_corr_lab_m2", 2.0), ("lab-cell door open 0.5 m2", "A_lab_cell_m2", 0.5)):
    p, f, _ = m.solve_cascade(dict(NET, **{key: a}), Cd, rho)
    r.line(f"  {nm}: p {p[0]:7.3f} {p[1]:7.3f} {p[2]:7.3f}, corr>lab {f['cl']:.4f}, lab>cell {f['lh']:.4f}")
    r.line(f"     mean speed in the door {(f['cl'] if a == 2.0 else f['lh']) / a:.4f} m/s, corr-lab {p[0] - p[1]:.5f} Pa")
r.save(c.out("l_d_hand"))
c.publish(one_room=-0.6 * (0.06 / (Cd * A)) ** 2)

r = Report()


def show(nm, net, fans, kk=k, supply=None):
    p, q, f, pJ = fn.solve(net, fans, kk, Cd, rho, supply)
    r.line(nm)
    r.line(f"  p {p['c']:8.3f} {p['l']:8.3f} {p['h']:8.3f} | duct {pJ:7.2f} | fans " + " ".join(f"{x:7.4f}" for x in q))
    r.line(f"  corr>lab {f['cl']:7.4f} lab>cell {f['lh']:8.4f} cell>out {f['h0']:8.4f} lab>out {f['l0']:8.4f}")
    return p, q, f, pJ


r.line("--- two equal small fans into one duct, no rooms (dp0 200, q0 0.2, a 300)")
F0 = dict(room="x", dp0=200.0, q0=0.2, a=300.0)


def pair(fs, kk):
    lo, hi = 0.0, 400.0                       # duct pressure
    flow = lambda f, pJ: one(lambda q: fn.rise(f, q) - f["a"] * q - pJ, -1.0, 1.0)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if kk * sum(flow(f, mid) for f in fs) ** 2 > mid:
            lo = mid
        else:
            hi = mid
    return lo, [flow(f, lo) for f in fs]


for nm, fs in (("one fan alone", [F0]), ("two equal fans", [F0, F0]), ("old fan beside a strong one", [F0, dict(F0, dp0=500.0, q0=0.3)])):
    pJ, q = pair(fs, k)
    r.line(f"  {nm}: duct {pJ:7.2f} Pa, flows " + " ".join(f"{x:.4f}" for x in q) + f", sum {sum(q):.4f}")
r.line("--- the day of the three rooms, real fans")
show("base", NET, [lab, cell])
for ld in (1.5, 2.0, 3.0):
    show(f"cell filter x {ld}", NET, [lab, dict(cell, load=ld)])
# a stopped wheel: no rise and, here, no resistance of its own
show("cell fan stopped, duct open", NET, [lab, dict(cell, s=0.0, q0=1e6)])
show("cell fan stopped, damper closed", NET, [lab])
show("both exhaust fans stopped, dampers closed", NET, [dict(room="x", fixed=0.0, a=0.0)])
show("supply stopped", NET, [lab, cell], supply=0.0)
r.save(c.out("l_g_shared"))

r = Report()
r.line("--- the store: how much air must leave a room to change its pressure by 10 Pa")
for nm, V in (("laboratory 120 m3", 120.0), ("cells 3.6 m3", 3.6)):
    dV = V * 10 / (SH["gamma"] * SH["p_atm_Pa"])
    r.line(f"  {nm}: {dV * 1e3:.4f} litre, at 0.06 m3/s {dV / 0.06 * 1e3:.2f} ms, at 0.12 {dV / 0.12 * 1e3:.2f} ms")
tau = SH["fan_tau_s"]
r.line(f"--- fans slow as 1/(1+t/tau), tau {tau} s")
r.line("  t (s)  speed | A: exhaust fans slow, supply runs | B: all three slow")
rowsT = []
for t in (0.0, 1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 8.0, 10.0):
    w = 1 / (1 + t / tau)
    pA, qA, fA, _ = fn.solve(NET, [dict(lab, s=w), dict(cell, s=w)], k, Cd, rho)
    pB = [x * w * w for x in m.solve_cascade(NET, Cd, rho)[0]]
    rowsT.append((t, w, pA["c"], pA["l"], pA["h"], fA["h0"], pB[2]))
    r.line(f"  {t:4.1f}  {w:.3f} | {pA['c']:7.3f} {pA['l']:7.3f} {pA['h']:7.3f} cell>out {fA['h0']:7.4f} lab>cell {fA['lh']:7.4f} | cell {pB[2]:7.3f}")


def cross(fun, lo=0.0, hi=60.0):
    for _ in range(50):
        mid = 0.5 * (lo + hi)
        lo, hi = (mid, hi) if fun(mid) < 0 else (lo, mid)
    return 0.5 * (lo + hi)


tA = cross(lambda t: fn.solve(NET, [dict(lab, s=1 / (1 + t / tau)), dict(cell, s=1 / (1 + t / tau))], k, Cd, rho)[0]["h"])
tC = cross(lambda t: m.solve_cascade(dict(NET, extract_lab_m3_s=.12 / (1 + t / tau), extract_cell_m3_s=.06 / (1 + t / tau)), Cd, rho, (0., -1., -1.))[0][2])
r.kv("cell pressure crosses zero, fan curves", tA, ".3f", "s")
r.kv("cell pressure crosses zero, flows simply x speed", tC, ".3f", "s")
r.kv("speed share at the crossing, fan curves", 1 / (1 + tA / tau), ".4f")
r.kv("B: cell pressure after 10 s", rowsT[-1][-1], ".3f", "Pa")
r.kv("B: time until the cell is weaker than 1 Pa", tau * (math.sqrt(10.0847) - 1), ".2f", "s")
r.save(c.out("l_g_time"))
c.publish(time_cross=tA, time_cross_flow=tC, time_B10=rowsT[-1][-1])
