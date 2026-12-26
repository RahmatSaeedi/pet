"""Lesson h-seg: why the potentially contaminated catchment is kept small and
separate: volumes, concentrations, hold-up time and detection margin, segregated
against mixed."""
import math

import common as c
import model as m
from homayoun.report import Report

RF = c.R("rainfall")
H = c.R("holdup")
V = c.V()
a, b, cc = RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"]
dur = 40.0
i40 = m.idf(a, b, cc, dur)
depth = i40 * dur / 60.0
A_ap = RF["apron_area_m2"]
C_ap = RF["runoff_C"][1]
A_site = V["A_site_ha"] * 1.0e4
Cw = V["C_weighted"]
r = Report()
r.kv("storm duration", dur, ".0f", "min")
r.kv("intensity i(40 min)", i40, ".3f", "mm/h")
r.kv("rainfall depth", depth, ".3f", "mm")
r.line()
v_ap = A_ap * C_ap * depth / 1000.0
v_site = A_site * Cw * depth / 1000.0
r.kv("apron area / site area", A_ap, ".0f", "m2").lines[-1] += f" / {A_site:.0f}"
r.kv("apron share of the site area", A_ap / A_site, ".5f")
r.kv("runoff volume from the apron", v_ap, ".3f", "m3")
r.kv("runoff volume from the whole site", v_site, ".2f", "m3")
r.kv("ratio site / apron", v_site / v_ap, ".3f")
r.line()
A0 = H["event_activity_MBq"] * 1e6
Cr = H["reference_Bq_per_m3"]
Cmin = V["Cmin"]
th = c.half_life_s("F-18") / 3600.0
r.line("an F-18 spill of %.0f MBq washed off in this storm" % H["event_activity_MBq"])
r.line("                         segregated      mixed into the site drain")
cs, cm_ = A0 / v_ap, A0 / v_site
hs, hm = m.holdup_time_h(th, cs, Cr), m.holdup_time_h(th, cm_, Cr)
r.line(f"  volume to hold m3      {v_ap:10.2f}      {v_site:12.2f}")
r.line(f"  concentration Bq/m3    {cs:10.3e}      {cm_:12.3e}")
r.line(f"  hold time to Cr  h     {hs:10.3f}      {hm:12.3f}")
r.line(f"  C / detection conc.    {cs / Cmin:10.1f}      {cm_ / Cmin:12.1f}")
r.line(f"  volume x hold time     {v_ap * hs:10.1f}      {v_site * hm:12.1f}  m3 h")
r.kv("extra decay time bought by dilution", hs - hm, ".3f", "h")
r.kv("volume penalty of dilution", v_site / v_ap, ".3f")
r.line()
r.line("smaller uncovered apron (the rest roofed and drained clean)")
r.line("  uncovered m2   volume m3   hold volume as share of the 900 m2 case")
for A in (900.0, 600.0, 300.0, 150.0):
    v = A * C_ap * depth / 1000.0
    r.line(f"  {A:9.0f}      {v:8.2f}      {v / v_ap:8.4f}")
r.line()
r.line("first-flush rule of thumb: volume for the first d mm over the apron")
for d in (2.0, 5.0, 10.0):
    r.line(f"  {d:4.1f} mm -> {A_ap * C_ap * d / 1000:7.3f} m3")
r.save(c.out("l_h_seg"))
c.publish(i40_ev=i40, depth40=depth, v_apron=v_ap, v_site40=v_site, v_ratio=v_site / v_ap, conc_seg=cs, conc_mixed=cm_, hold_seg_h=hs, hold_mixed_h=hm,
          vh_seg=v_ap * hs, vh_mixed=v_site * hm, margin_seg=cs / Cmin, margin_mixed=cm_ / Cmin, apron_share=A_ap / A_site)
