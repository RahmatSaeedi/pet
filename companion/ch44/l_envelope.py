"""Lesson g-envelope: U-value from layer resistances, surface temperature,
condensation margin against a given dew point, bridges and air leakage."""
import math

import common as c
import model as m
from homayoun.report import Report

E = c.R("envelope")
lay, lam = E["layers_mm"], E["lambda_W_mK"]
rsi, rse, ti, te, td = E["r_si"], E["r_se"], E["t_in_C"], E["t_out_C"], E["t_dew_C"]
names = ["internal render", "concrete", "insulation", "external finish"]
r = Report()
r.line("layer            d mm   lambda   R = d/lambda  share of R")
Rs = [d / 1000.0 / l for d, l in zip(lay, lam)]
Rt = rsi + rse + sum(Rs)
r.line(f"{'inner surface film':<16}            {rsi:8.3f}   {rsi / Rt:7.3f}")
for n, d, l, R in zip(names, lay, lam, Rs):
    r.line(f"{n:<16} {d:5.0f}  {l:6.3f}  {R:10.4f}   {R / Rt:7.3f}")
r.line(f"{'outer surface film':<16}            {rse:8.3f}   {rse / Rt:7.3f}")
U, Rtot = m.u_value(lay, lam, rsi, rse)
r.kv("total resistance", Rtot, ".4f", "m2 K/W")
r.kv("U", U, ".4f", "W/(m2 K)")
r.kv("heat flux at dT = 27 K", U * (ti - te), ".3f", "W/m2")
r.line()
r.line("temperature through the wall (steady state), inside to outside:")
T = ti
q = U * (ti - te)
r.line(f"  room air                {T:7.3f} C")
T -= q * rsi
r.line(f"  inner surface           {T:7.3f} C")
for n, R in zip(names, Rs):
    T -= q * R
    r.line(f"  after {n:<16} {T:7.3f} C")
r.line(f"  (outside air should be  {te:7.3f} C; after outer film {T - q * rse:7.3f})")
tsi = m.t_surface(U, rsi, ti, te)
r.kv("inner surface temperature", tsi, ".3f", "C")
r.kv("dew point of the room air (teaching value)", td, ".1f", "C")
r.kv("margin to condensation", tsi - td, ".3f", "K")
frsi = (tsi - te) / (ti - te)
r.kv("temperature factor f = (Tsi-Te)/(Ti-Te)", frsi, ".4f")
U0, R0 = m.u_value([lay[0], lay[1], lay[3]], [lam[0], lam[1], lam[3]], rsi, rse)
r.kv("U with no insulation", U0, ".4f", "W/(m2 K)")
r.kv("inner surface, no insulation", m.t_surface(U0, rsi, ti, te), ".3f", "C")
r.kv("f without insulation", (m.t_surface(U0, rsi, ti, te) - te) / (ti - te), ".4f")
r.line()
# thermal bridge by area weighting
fb, ub = E["bridge_frac"], E["u_bridge"]
Ueff = (1 - fb) * U + fb * ub
r.kv("bridge area fraction", fb, ".3f")
r.kv("U of the bridge", ub, ".2f", "W/(m2 K)")
r.kv("effective U", Ueff, ".4f", "W/(m2 K)")
r.kv("increase over clear wall", Ueff / U - 1, ".4f")
tsb = m.t_surface(ub, rsi, ti, te)
r.kv("inner surface temperature at the bridge", tsb, ".3f", "C")
r.kv("margin at the bridge", tsb - td, ".3f", "K")
r.line()
dT = ti - te
area = 4000.0
Qc = Ueff * area * dT
Qa = m.infiltration_W(E["ach"], E["volume_m3"], dT)
r.kv("conduction, 4000 m2 of wall", Qc, ".1f", "W")
r.kv("air leakage at 0.1 /h, 12000 m3", Qa, ".1f", "W")
r.kv("air leakage / conduction", Qa / Qc, ".4f")
for ach in (0.05, 0.1, 0.3, 1.0):
    r.line(f"  ach {ach:5.2f}/h: {m.infiltration_W(ach, E['volume_m3'], dT):9.1f} W")
c.publish(env_U=U, env_tsi=tsi, env_margin=tsi - td, env_bridge_margin=tsb - td)
r.save(c.out("l_envelope"))
