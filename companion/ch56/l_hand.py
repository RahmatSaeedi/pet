r"""Numbers of the running text that no lesson program prints: hand arithmetic, guesses, self-tests."""
import math

import common as c
import model as m
import l_pneu as lp
from homayoun.report import Report

r = Report()
bar, P0, g = 1e5, c.P0, c.G
kv = r.kv


def hole(p_bar, d, gam=1.4, M=c.M_AIR, Cd=c.ORI["Cd"]):
    return m.hole_free_flow(p_bar * bar, d, Cd, c.T0, M * 1e-3, gam, c.R, P0) * 6e4


r.line("free air and receiver")
f7 = (7 * bar + P0) / P0
kv("factor at 7 bar(g)", f7, ".3f")
kv("valve stroke at 6 / 8 bar(g)", 0.25 * (6 * bar + P0) / P0, ".3f", "L")
kv("   at 8 bar(g)", 0.25 * (8 * bar + P0) / P0, ".3f", "L")
Qu, Qc = c.hv(56, "air.use_free_L_min"), c.hv(56, "air.capacity_free_L_min")
kv("one litre per minute less of use saves capacity", 1.25 / 0.8, ".4f", "L/min")
kv("free air in 1.4 m3 between 7 and 4.5 bar(g)", 1.4 * 2.5 * bar / P0 * 1e3, ".0f", "L")
kv("pressure fall at 70.6 L/min in 1.4 m3", 70.59 / 1400 * P0 / bar, ".4f", "bar/min")
kv("same with a damper pressure of 5.5", m.receiver_time_s(1.4, 7, 5.5, Qu * .55, P0) / 60, ".1f", "min")
kv("weekend mean flow the ring can feed for 24 h", 3454 / 1440, ".2f", "L/min")
r.line()
r.line("small holes, air, Cd 0.8")
for p, d in ((8.01325, 1.0), (8.01325, 2.0), (4.0, 1.0), (2.0, 1.0)):
    kv(f"hole {d} mm at {p:.2f} bar abs", hole(p, d), ".1f", "L/min")
kv("choking limit upstream for flow to the atmosphere", P0 / m.critical_ratio(1.4) / bar, ".3f", "bar abs")
kv("sound speed in the throat, N2 at 293 K", math.sqrt(1.4 * c.R * c.T0 * 2 / 2.4 / (c.M_N2 * 1e-3)), ".0f", "m/s")
kv("sound speed N2 at 293 K, ideal", math.sqrt(1.4 * c.R * c.T0 / (c.M_N2 * 1e-3)), ".1f", "m/s")
kv("bubble: p falls to half in tau times", math.log(2), ".3f")
A1 = math.pi / 4 * 1e-6
tau1 = m.tank_tau(0.05, A1, 0.8, 1.4, c.M_N2 * 1e-3, c.T0, c.R)
kv("50 L cylinder, 1 mm hole: tau", tau1, ".0f", "s")
kv("   from 200 to 100 bar", tau1 * math.log(2) / 60, ".1f", "min")
kv("   straight line at the first flow, to zero", tau1 / 60, ".1f", "min")
kv("   left after 2 tau", 100 * math.exp(-2), ".1f", "%")
kv("compressible orifice at 1.5 bar abs, share of choked", (lambda q: q)(
    math.sqrt(2 / 0.4 * ((1 / 1.5) ** (2 / 1.4) - (1 / 1.5) ** (2.4 / 1.4))) / (math.sqrt(1.4) * (2 / 2.4) ** 3)), ".3f")
r.line()
r.line("sourcebook of the US DOE, 100 psi gauge, perfect hole")
for inch, printed in ((1 / 16, 6.5), (1 / 8, 26.0), (1 / 4, 104.0)):
    p = 100 * 6894.757 + 101325.0
    q = m.hole_free_flow(p, inch * 25.4, 1.0, c.T0, c.M_AIR * 1e-3, 1.4, c.R, P0) * 6e4
    kv(f"{inch * 16:.0f}/16 inch: ours, cfm", q / 28.316847, ".2f", "cfm")
    kv("   printed", printed, ".1f", "cfm")
r.line()
r.line("water")
ps = c.psat
kv("squeeze without cooling: RH at 30 C", 100 * 0.6 * 8.01325e5 / P0, ".0f", "%")
kv("dew point of the intake air", m.invert_psat(0.6 * ps(30), ps), ".1f", "C")
kv("pressure at which the intake air just saturates at 35 C", ps(35) / (0.6 * ps(30)) * P0 / bar, ".2f", "bar abs")
kv("dew point 3 C at line pressure, at 1 atm", m.invert_psat(ps(3) * P0 / 8.01325e5, ps), ".1f", "C")
kv("winter 5 C RH 0.5: mixing ratio", 1e3 * m.mixing_ratio(.5 * ps(5), P0, c.M_H2O / c.M_AIR), ".2f", "g/kg")
w35, w5 = (1e3 * m.mixing_ratio(ps(T), 8.01325e5, c.M_H2O / c.M_AIR) for T in (35, 5))
kv("35 C at 8 bar", w35, ".2f", "g/kg")
kv("5 C at 8 bar", w5, ".2f", "g/kg")
kv("dropped in the cold pipe", 100 * (w35 - w5) / w35, ".1f", "%")
r.line()
r.line("capsule")
kv("force of the full pressure on the end", 35000 * c.A_TUBE, ".2f", "N")
kv("no drag: speed", math.sqrt(2 * lp.F0 * 60 / .025), ".0f", "m/s")
kv("no drag: time", math.sqrt(2 * 60 * .025 / lp.F0), ".3f", "s")
kv("half the time needs net pressure times", 2 ** 1.75, ".2f")
kv("twice the pressure, speed times", 2 ** (4 / 7), ".3f")
kv("twice the length, time times", lp.t_for_L(120) / lp.t_for_L(60), ".2f")
kv("two lines of 30 m against one of 60 m", 2 * lp.t_for_L(30) / lp.t_for_L(60), ".2f")
kv("F-18 left after 2 s; C-11", 100 * 2 ** (-2.014 / c.data.half_life("F-18", "s")), ".3f", "%")
kv("   C-11", 100 * 2 ** (-2.014 / c.data.half_life("C-11", "s")), ".2f", "%")
r.line()
r.line("purging: ln(C0/C) per volume of gas")
for x in (2.0, 5.0, 16.8):
    kv(f"fill to {x} times 1 atm and vent to 1 atm", math.log(x) / (x - 1), ".3f")
    kv(f"pump to 1/{x} atm and fill to 1 atm", math.log(x) / (1 - 1 / x), ".3f")
kv("pump to one tenth: cycles for 1e-5", math.log(20950) / math.log(10), ".2f")
kv("   gas for five cycles", 5 * .9 * .8, ".2f", "L")
kv("   fraction left after five", 0.2095e-5 * 1e6, ".2f", "ppm")
kv("mixing half as good: gas", 2 * 7.96, ".1f", "L")
r.line()
r.line("loads")
for n, mm in zip(c.LOAD["names"], c.LOAD["mass_kg"]):
    kv(n, mm, ".0f", "kg")
kv("one kWh lifts the yoke", 3.6e6 / 9000 / g, ".1f", "m")
kv("stop in 5 cm from 2 m: force over weight, mean", 2 / .05, ".0f")
kv("   with the weight itself", 1 + 2 / .05, ".0f")
kv("drum 1 m, yoke height of equal energy", 400 / 9000 * 100, ".1f", "cm")
kv("speed after 1 m", math.sqrt(2 * g), ".2f", "m/s")
kv("speed after 5 cm", math.sqrt(2 * g * .05), ".2f", "m/s")
kv("2 m/min in m/s", 2 / 60, ".4f")
kv("ratio of the two speeds", math.sqrt(2 * g * .05) * 30, ".0f")
kv("slack that gives factor 3", 1.5 * 5, ".1f", "mm")
kv("slack 5 cm, stretch 10 mm", m.slack_factor(.05, .01), ".2f")
kv("slack 5 cm, stretch 2.5 mm", m.slack_factor(.05, .0025), ".2f")
kv("speed for the same factor 5.58", 4.583 * math.sqrt(g * .005) * 60, ".0f", "m/min")
if __name__ == "__main__":
    r.save(c.out("l_hand"))
