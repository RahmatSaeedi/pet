"""Lesson j-gate: isolating a retained volume from the clean outfall: backwater
at the flood level (Chapter 42, read by name), failure probability with and
without common cause, and coincidence of fire and storm."""
import math

import common as c
import model as m
from homayoun.report import Report

FW = c.R("firewater")
RF = c.R("rainfall")
flood = c.hv(42, "flood.level_100a_ML")
flood4 = c.hv(42, "flood.level_1e4a_ML")
grade, inv = RF["grade_m"], FW["invert_m"]
r = Report()
r.kv("grade", grade, ".2f", "m")
r.kv("100-year flood level read from Chapter 42", flood, ".4f", "m")
r.kv("outfall invert (teaching)", inv, ".2f", "m")
r.kv("backwater head over the invert", flood - inv, ".4f", "m")
r.kv("static pressure on a closed outfall device", m.GW * (flood - inv), ".3f", "kPa")
r.kv("flood level 1e4 a (read, with its wide uncertainty)", flood4, ".4f", "m")
r.kv("that level above the grade", flood4 - grade, ".4f", "m")
r.line()
p1, p2, beta = FW["p_close_fail"], FW["p_close_fail2"], FW["beta_ccf"]
r.kv("p1 (outfall valve fails to close)", p1, ".3e")
r.kv("p2 (second device fails to close)", p2, ".3e")
r.kv("independent: p1 p2", p1 * p2, ".4e")
r.kv("beta-factor", beta, ".2f")
P = m.p_both_fail(p1, p2, beta)
r.kv("with common cause: beta min(p) + (1-beta)^2 p1 p2", P, ".4e")
r.kv("ratio to the independent value", P / (p1 * p2), ".3f")
r.kv("share of the total due to common cause", beta * min(p1, p2) / P, ".4f")
r.kv("one device alone", min(p1, p2), ".3e")
r.line()
r.line("beta against failure probability of the pair")
r.line("  beta     P(both)       ratio to independent")
for bt in (0.0, 0.01, 0.05, 0.10, 0.20):
    pp = m.p_both_fail(p1, p2, bt)
    r.line(f"  {bt:4.2f}   {pp:12.4e}   {pp / (p1 * p2):10.3f}")
r.line()
r.line("coincidence of a fire and a design storm")
T = FW["return_period_yr"]
HY = 8766.0
win = FW["duration_min"] / 60.0
rate = 1.0 / T
p_overlap = rate * (2.0 * win) / HY
r.kv("fire frequency", FW["p_fire_per_yr"], ".1e", "1/yr")
r.kv("storm rate for return period %.0f yr" % T, rate, ".3f", "1/yr")
r.kv("P(a storm overlaps a given %.0f h window)" % win, p_overlap, ".4e")
r.kv("joint frequency", FW["p_fire_per_yr"] * p_overlap, ".4e", "1/yr")
for Tr in (1.0, 10.0, 100.0):
    r.line(f"  return period {Tr:5.0f} yr: joint frequency {FW['p_fire_per_yr'] * (1.0 / Tr) * 2 * win / HY:.3e} 1/yr")
r.save(c.out("l_j_gate"))
c.publish(back_head=flood - inv, back_kPa=m.GW * (flood - inv), P_both_indep=p1 * p2, P_both_ccf=P, ccf_ratio=P / (p1 * p2), ccf_share=beta * min(p1, p2) / P,
          p_overlap=p_overlap, joint_freq=FW["p_fire_per_yr"] * p_overlap, flood4_over_grade=flood4 - grade, flood_read=flood)
