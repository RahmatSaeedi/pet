r"""Numbers of the short pieces that carry the depth of the lessons: limits, sensitivities, second readings.
Raw strings only.  Run from the project root: python -X utf8 companion/ch56/l_more.py"""
import math

import common as c
import l_pneu as lp
import model as m
from homayoun.report import Report

bar, P0, g, R, T0 = 1e5, c.P0, c.G, c.R, c.T0
r = Report()
kv = r.kv
r.line("demand and pressure")
S = c.SUP
at = lambda pg: sum(q for _, q in m.demand_items(c.CONS, pg, P0, c.SHOT_FREE_L))
kv("valves and dampers, 8 against 6 bar(g)", (8 * bar + P0) / (6 * bar + P0), ".3f")
kv("whole use, 8 against 6 bar(g)", at(8.0) / at(6.0), ".3f")
kv("dampers", 24 * 4 / 60 * 1.5 * (7 * bar + P0) / P0, ".1f", "L/min")
Qu, Qc = c.hv(56, "air.use_free_L_min"), c.hv(56, "air.capacity_free_L_min")
kv("capacity with a leak share of 0.30", m.capacity_from_use(Qu, .30, S["growth"]), ".0f", "L/min")
leak = S["leak_share"] * Qc
V = S["receiver_m3"] + S["pipe_m3"]
kv("essential use", Qu * S["essential_share"], ".1f", "L/min")
kv("store with the leak, essential use", m.receiver_time_s(V, 7, 4.5, Qu * S["essential_share"] + leak, P0) / 60, ".1f", "min")
kv("store with the leak, all consumers", m.receiver_time_s(V, 7, 4.5, Qu + leak, P0) / 60, ".1f", "min")
for x in (.5, .25, .1):
    kv(f"cycle of 1 m3 at Q/Qc = {x}", m.cycle_time_s(1.0, 1.0, Qc, x * Qc, P0) / 60, ".0f", "min")
r.line()
r.line("water")
ps = c.psat
kv("density of dry air, intake 30 C", (P0 - .6 * ps(30)) * c.M_AIR * 1e-3 / (R * 303.15), ".2f", "kg/m3")
kv("vapour pressure after pressing", .6 * ps(30) * 8.01325e5 / P0, ".0f", "Pa")
kv("RH of air with pdp 3 C in a pipe of 5 C", 100 * ps(3) / ps(5), ".0f", "%")
kv("winter air: share lost in the 5 C pipe", 100 * (1 - .68 / 2.68), ".0f", "%")
r.line()
r.line("filters and pair")
kv("bypass 0.001, three filters: penetration", .001 + .999 * 5e-7, ".5g")
kv("   with a fourth filter of 0.001: smaller by", 100 * (1 - (.001 + .999 * 5e-10) / (.001 + .999 * 5e-7)), ".2f", "%")
kv("three filters of 0.1 against ours", 1e-3 / 5e-7, ".0f")
u = c.REL["u_comp"]
for b in (0, .05, .1, .2, 1):
    kv(f"beta {b}: hours a year", 8766 * m.unavailability_two(u, b), ".0f")
b = c.REL["beta"]
kv("third compressor, beta 0.1", 8766 * (b * u + ((1 - b) * u) ** 3), ".0f", "h")
kv("   common part; separate part", 8766 * b * u, ".0f", "h")
kv("   separate part", 8766 * ((1 - b) * u) ** 2, ".0f", "h")
s_, t_ = b * u, ((1 - b) * u) ** 2
kv("sum against 1-(1-a)(1-b)", 100 * ((s_ + t_) / (s_ + t_ - s_ * t_) - 1), ".2f", "%")
r.line()
r.line("capsule: one input at a time")


def trip(L=60.0, dp=.35, mass=25.0, fr=.5, K=1.5):
    Ac, D = c.A_TUBE, c.D_TUBE
    dpn = dp * bar - fr / Ac
    rho = m.density_ideal(P0 + dpn / 2, T0, c.M_AIR * 1e-3, R)
    v, f, _ = m.steady_speed(dpn, L, D, rho, c.MU, K, c.M20.f_blasius)
    M = mass * 1e-3 + rho * Ac * L
    return m.transit_time(M, dpn * Ac, Ac * rho * (f * L / D + K) / 2, L), v, M * v / (dpn * Ac)


t0 = trip()[0]
SENS = [("L90", dict(L=90.)), ("L30", dict(L=30.)), ("dp30", dict(dp=.30)), ("F2", dict(fr=2.)), ("m50", dict(mass=50.)), ("K3", dict(K=3.))]
pub = {}
for k, a in SENS:
    d = 100 * (trip(**a)[0] / t0 - 1)
    kv("change " + k, d, "+.1f", "%")
    pub["sens_" + k] = d
kv("twice the length, f ~ u^(-1/4): 2^(11/7)", 2 ** (11 / 7), ".2f")
t6, v6, tau6 = trip(L=6.0)
kv("6 m: closed form", t6, ".3f", "s")
kv("   L/v + tau ln2", 6 / v6 + tau6 * math.log(2), ".3f", "s")
kv("free fall equal to 12.1 J of 25 g", lp.v_ss ** 2 / (2 * g), ".0f", "m")
r.line()
r.line("gas")
RT = R * T0
Vch, dead = 62.832e-6, 200e-6
n = lambda p, v: p * bar * v / RT
use = n(175, .05)
kv("fills, line emptied to vacuum", use / n(17, Vch + dead), ".0f")
kv("fills, line vented to 1 atm", use / ((17 * bar - P0) * (Vch + dead) / RT), ".0f")
kv("fills, dead volume 50 cm3", use / n(17, Vch + 50e-6), ".0f")
mdot = 1.82e-3
kv("fill through 0.5 mm from 50 bar, chamber", n(17, Vch) * 28.014 / 1.82, ".2f", "s")
kv("   with the dead volume", n(17, Vch + dead) * 28.014 / 1.82, ".1f", "s")
x = 1 + 0.2
kv("no heat from the wall, after one tau: gas left", 100 * x ** -5, ".0f", "%")
kv("   pressure left", 100 * x ** -7, ".0f", "%")
kv("cycles to 17 bar for 21 000", math.log(20950) / math.log(17e5 / P0), ".2f")
kv("   gas of four", 4 * .8 * (17e5 / P0 - 1), ".0f", "L")
kv("   dilution by three", (17e5 / P0) ** 3, ".0f")
kv("one volume, continuous: left", math.exp(-1), ".2f")
Q0 = m.hole_free_flow(200e5, 3.0, .8, T0, c.M_N2 * 1e-3, 1.4, R, P0)
tau = m.tank_tau(.05, math.pi / 4 * 9e-6, .8, 1.4, c.M_N2 * 1e-3, T0, R)
kv("3 mm at 200 bar: first flow times tau", Q0 * tau, ".2f", "m3")
r.line()
r.line("loads")
kv("half yoke against drum", 9000 / 400, ".1f")
for d in (2.5, 5, 10):
    kv(f"added part at 2 m/min, stretch {d} mm", 2 / 60 / math.sqrt(g * d / 1e3), ".2f")
kv("period of the rope oscillation", 2 * math.pi * math.sqrt(.005 / g), ".2f", "s")
kv("   a quarter of it", .5 * math.pi * math.sqrt(.005 / g), ".3f", "s")
mass, Ven, H = 9000.0, 2.4 * 1.1 * 1.4, 8.5
vin = math.sqrt(2 * g * 5)
k, vt = m.water_params(mass, Ven, 2.4 * 1.1, 1.0, 1000.0, g)
k2, vt2 = m.water_params(mass, Ven, 1.1 * 1.4, 1.0, 1000.0, g)
v = m.speed_in_water(vin, k, vt, H)
v2 = m.speed_in_water(vin, k2, vt2, H)
geff = g * (1 - 1000 * Ven / mass)
E0, Ek, Eb = mass * g * (5 + H) / 1e3, .5 * mass * v * v / 1e3, 1000 * Ven * g * H / 1e3
kv("5 m above the water: potential energy to 8.5 m deep", E0, ".0f", "kJ")
kv("   arrives", Ek, ".0f", "kJ")
kv("   raised the displaced water", Eb, ".0f", "kJ")
kv("   given to the water by drag", E0 - Ek - Eb, ".0f", "kJ")
kv("no water at all: speed", math.sqrt(2 * g * (5 + H)), ".1f", "m/s")
kv("buoyancy only", math.sqrt(vin ** 2 + 2 * geff * H), ".1f", "m/s")
kv("buoyancy and drag", v, ".1f", "m/s")
kv("narrow end first", .5 * mass * v2 * v2 / 1e3, ".0f", "kJ")
kv("terminal speed", vt, ".2f", "m/s")
kv("half the drag coefficient: terminal speed times", math.sqrt(2), ".2f")
kv("half yoke over the pool, 3 m: dry; at core depth", mass * g * 3 / 1e3, ".0f", "kJ")
kv("   at core depth", .5 * mass * m.speed_in_water(math.sqrt(2 * g * 3), k, vt, H) ** 2 / 1e3, ".0f", "kJ")
r.line()
r.line("laboratory gas")
one = 50 * 175 * bar / P0
kv("one cylinder, 200 to 25 bar", one, ".0f", "L")
kv("   200 to 50 bar", 50 * 150 * bar / P0, ".0f", "L")
kv("cell cylinders if changed at 50 bar", 2 * 60 * 8766 / (50 * 150 * bar / P0), ".0f")
kv("cell against carrier: flow", 2000 / 60, ".0f")
kv("   time", 8766 / 2000, ".1f")
kv("   product", 2000 / 60 * 8766 / 2000, ".0f")
kv("0.002 mL/min of air in a year", .002 * 60 * 8766 / 1000, ".2f", "L")
kv("hydrogen to 1 %: exact", -80000 * math.log(.99), ".0f", "min")
kv("leak guide: first flow over mean flow, 7 to 3.5 bar(g)", (lambda a, b: a * math.log(a / b) / (a - b))(8.01325, 4.51325), ".2f")
r.save(c.out("l_more"))
if __name__ == "__main__":
    c.publish(**pub)
