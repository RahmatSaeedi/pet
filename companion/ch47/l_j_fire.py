"""Lesson j-fire: the retention volume of contaminated fire water: terms, rain depth
from the IDF curve, sensitivity, concentration and what dilution could never do."""
import math

import common as c
import model as m
from homayoun.report import Report

FW = c.R("firewater")
RF = c.R("rainfall")
H = c.R("holdup")
a, b, cc = RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"]
dur = FW["duration_min"]
i = m.idf(a, b, cc, dur)
depth = i * dur / 60.0
r = Report()
r.kv("fire-water flow", FW["flow_L_min"], ".0f", "L/min")
r.kv("duration", dur, ".0f", "min")
r.kv("rainfall intensity for that duration", i, ".3f", "mm/h")
r.kv("rainfall depth", depth, ".3f", "mm")
v = m.retention_volume(FW["flow_L_min"], dur, depth, FW["catchment_m2"], FW["runoff_C"], FW["spill_m3"], FW["freeboard_fraction"])
r.line()
r.kv("fire water", v["firewater"], ".3f", "m3")
r.kv("rain runoff from the catchment", v["rain"], ".3f", "m3")
r.kv("spill and process inventory", v["spill"], ".3f", "m3")
r.kv("sum", v["sum"], ".3f", "m3")
r.kv("with freeboard fraction %.2f" % FW["freeboard_fraction"], v["design"], ".3f", "m3")
r.kv("fire water share of the sum", v["firewater"] / v["sum"], ".4f")
r.line()
r.line("sensitivity: design volume (m3) against flow and duration")
r.line("  flow L/min    60 min   120 min   180 min")
grid = {}
for fl in (2000.0, 3000.0, 4000.0):
    row = []
    for d in (60.0, 120.0, 180.0):
        dp = m.idf(a, b, cc, d) * d / 60.0
        vv = m.retention_volume(fl, d, dp, FW["catchment_m2"], FW["runoff_C"], FW["spill_m3"], FW["freeboard_fraction"])["design"]
        grid[(fl, d)] = vv
        row.append(vv)
    r.line(f"  {fl:8.0f}   {row[0]:8.1f}  {row[1]:8.1f}  {row[2]:8.1f}")
r.line()
r.line("covering the catchment (roof over the apron): rain term -> 0")
v0 = m.retention_volume(FW["flow_L_min"], dur, 0.0, FW["catchment_m2"], FW["runoff_C"], FW["spill_m3"], FW["freeboard_fraction"])
r.kv("design volume without rain", v0["design"], ".3f", "m3")
r.kv("saving", v["design"] - v0["design"], ".3f", "m3")
r.line()
A0 = H["event_activity_MBq"] * 1e6
Cr = H["reference_Bq_per_m3"]
Cf = A0 / v["sum"]
th = c.half_life_s("F-18") / 3600.0
r.kv("inventory washed in (F-18 example)", H["event_activity_MBq"], ".0f", "MBq")
r.kv("concentration in the retained volume", Cf, ".4e", "Bq/m3")
r.kv("F-18 hold time to the reference", m.holdup_time_h(th, Cf, Cr), ".3f", "h")
r.kv("volume needed to DILUTE to the reference", A0 / Cr, ".1f", "m3")
r.kv("ratio dilution volume / retained volume", A0 / Cr / v["sum"], ".2f")
r.line()
pump = 10.0
r.kv("pump-out rate (teaching)", pump, ".1f", "m3/h")
r.kv("time to empty the design volume", v["design"] / pump, ".2f", "h")
r.kv("plan area for 0.30 m depth", v["design"] / 0.30, ".1f", "m2")
r.save(c.out("l_j_fire"))
c.publish(fw_vol=v["firewater"], fw_rain=v["rain"], fw_sum=v["sum"], fw_design=v["design"], fw_i=i, fw_depth=depth, fw_norain=v0["design"],
          fw_conc=Cf, fw_hold_F18=m.holdup_time_h(th, Cf, Cr), fw_dilute_vol=A0 / Cr, fw_g2000_60=grid[(2000.0, 60.0)], fw_g4000_180=grid[(4000.0, 180.0)],
          fw_share=v["firewater"] / v["sum"], fw_empty_h=v["design"] / pump)
