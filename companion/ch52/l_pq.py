"""Lesson g-quality: voltage dips at the common bus, and DC-link ride-through."""
import math

import common as c
import model as m
from homayoun.report import Report

r = Report()
g, t = c.GRID, c.TR
u_r, _ = m.tr_r_x(t["u_k"], t["P_k_kW"], t["S_kVA"])
z = m.sc_impedance_pu(1e6, g["S_sc_mv_MVA"] * 1e6, g["X_over_R_mv"], t["S_kVA"] * 1e3, t["u_k"], u_r)
S_sc_kVA = 1e3 / abs(z)
# [start: solve]
S_start = m.motor_start_kVA(c.MOT["largest_motor_kW"], c.MOT["eta_motor"],
                            c.MOT["pf_motor"], c.MOT["lr_multiple"])
dip_motor = m.dip_pcc(S_start, S_sc_kVA)
dip_ct = m.dip_pcc(c.SCN["S_peak_kVA"], S_sc_kVA)
Pscan = 9.0 * 0.8 * 1e3          # ONE scanner: half of the demand of the pair
Cf = c.SCN["dc_link_C_mF"] * 1e-3
tr = m.dc_link_ridethrough(Cf, c.SCN["dc_link_V"], c.SCN["v_min_V"], Pscan)
# [end: solve]
r.kv("short-circuit power at the LV bus", S_sc_kVA / 1e3, ".2f", "MVA")
r.kv("largest motor start", S_start, ".0f", "kVA")
r.kv("dip from that start, grid supply", dip_motor * 100, ".2f", "%")
r.kv("dip from the CT pulse, grid supply", dip_ct * 100, ".2f", "%")
S_dg = 630.0 / c.DSL["Xd2_pu"]
r.kv("dip from the CT pulse, on the diesel", m.dip_pcc(c.SCN["S_peak_kVA"], S_dg) * 100, ".2f", "%")
r.kv("dip from the motor start, on the diesel", m.dip_pcc(S_start, S_dg) * 100, ".2f", "%")
r.line()
r.kv("DC-link energy 560 V to 400 V", 0.5 * Cf * (560 ** 2 - 400 ** 2), ".0f", "J")
r.kv("scanner electronics load", Pscan / 1e3, ".1f", "kW")
r.kv("ride-through time", tr * 1e3, ".1f", "ms")
r.kv("in cycles of 50 Hz", tr * g["f_Hz"], ".2f")
r.kv("fault-clearing time of the downstream relay", 0.211, ".3f", "s (l_prot, 5 kA)")
r.kv("ratio clearing / ride-through", 0.211 / tr, ".1f")
r.line()
r.line("hand figure of the lesson, recomputed here: two motors together on the diesel")
r.kv("two motors started together, on the diesel", m.dip_pcc(2 * S_start, S_dg) * 100, ".2f", "%")
r.kv("classroom ceiling (a threshold, not a limit)", c.DSL["dV_max"] * 100, ".0f", "%")
r.save(c.out("l_pq"))
