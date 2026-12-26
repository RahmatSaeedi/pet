"""WE 39-4 (N): annual mean Ar-41 concentration at 500 m in the busiest
sector of the fictional wind rose, split by stability class."""
import math

import chain as ch
import common as c
from common import Report, m

wr = c.reg("wind_rose.sectors")
g = c.reg("stack.geometry")
b = c.reg("stack.briggs")
F = m.buoyancy_flux(g["exit_velocity_m_s"], g["stack_diameter_m"],
                    g["exit_temperature_K"], g["ambient_temperature_K"])
lam = math.log(2.0) / c.ch32("ar41.half_life")["value"]
R = c.ch32("ar41.production_rate.open_beam_tube_D_6_cm.section_integrated")["value"]
Q = m.box_release_rate(R, lam, c.reg("ar41.hall")["vent_rate_per_h"] / 3600.0)
x = 500.0
fmax = max(wr["freq"])
r = Report()
r.kv("Q", Q, ".4e", "Bq/s")
r.kv("busiest-sector frequency f", fmax, ".2f")
r.kv("sector width 2 pi x / 16", 2 * math.pi * x / 16, ".2f", "m")
rows = []
tot = 0.0
for cls, share in wr["class_share"].items():
    u10 = ch.met(cls)[0]
    p = c.reg("stability.wind_profile_exponent")[cls]
    u = m.power_law_wind(u10, g["stack_height_m"], p)
    H = g["stack_height_m"] + m.momentum_rise(g["exit_velocity_m_s"], g["stack_diameter_m"], u,
                                              b["momentum_coeff"]) \
        + m.briggs_rise(F, u, x, b["buoyant_coeff"], b["xstar_coeff"], b["xfinal_over_xstar"])
    sz = float(ch.sigmas(cls, x)[1])
    cc = m.sector_chi_q(u, H, sz, x)
    part = fmax * share * cc * math.exp(-lam * x / u)
    tot += part
    rows.append([cls, share, u, H, sz, cc, part * Q])
r.line()
r.table(["class", "share", "u m/s", "H eff", "sz m", "chi_sec s/m3", "C_class Bq/m3"], rows,
        ["s", ".2f", ".3f", ".2f", ".2f", ".3e", ".3e"])
r.kv("annual mean concentration, sum over classes", tot * Q, ".4e", "Bq/m3")
big = max(rows, key=lambda z: z[-1])
r.line("largest single class contribution: %s, share of the sum %.3f" % (big[0], big[-1] / (tot * Q)))
c.save(r, "we4_rose")
