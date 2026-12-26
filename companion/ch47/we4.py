"""WE 47-4: retention volume for contaminated fire water, tank, hold-up and flotation."""
import math

import common as c
import model as m
from homayoun.report import Report

FW = c.R("firewater")
RF = c.R("rainfall")
F = c.R("footing")
L = c.R("soil_layers")
H = c.R("holdup")
a, b, cc = RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"]
flow, dur, ap, sp = FW["we4_flow_L_min"], FW["we4_duration_min"], FW["we4_apron_m2"], FW["we4_spill_m3"]
r = Report()


# [start: solve]
depth = m.idf(a, b, cc, dur) * dur / 60.0
v = m.retention_volume(flow, dur, depth, ap, RF["runoff_C"][1], sp,
                       FW["freeboard_fraction"])
# [end: solve]
r.kv("rainfall depth over the fire duration", depth, ".3f", "mm")
r.kv("fire water", v["firewater"], ".3f", "m3")
r.kv("rain runoff from the apron (C = 0.90)", v["rain"], ".3f", "m3")
r.kv("spill", v["spill"], ".3f", "m3")
r.kv("sum", v["sum"], ".3f", "m3")
r.kv("design volume (freeboard 0.20)", v["design"], ".3f", "m3")
dep = FW["we4_inner_depth_m"]
Ain = v["design"] / dep
side = math.sqrt(Ain)
r.kv("inner plan area at 2.5 m depth", Ain, ".2f", "m2")
r.kv("square side", side, ".3f", "m")
# flotation of the empty tank (square), cover 0.5 m
tw, ts, cover = F["wall_t_m"], F["slab_t_m"], F["tank_cover_m"]
ox = side + 2 * tw
area = ox * ox
zb = cover + ts + dep + ts
Wc = F["gamma_concrete"] * (2 * area * ts + (area - side * side) * dep)
gm, gs = m.layer_gamma(L, 0, False), m.layer_gamma(L, 0, True)
RFg = RF["grade_m"]
zflood = RFg - c.hv(42, "flood.level_100a_ML")
dry = min(zflood, cover)
Wf = Wc + (gm * dry + gs * (cover - dry)) * area
Uf = m.GW * (zb - zflood) * area
r.kv("outer plan area", area, ".2f", "m2")
r.kv("base depth", zb, ".3f", "m")
r.kv("concrete weight", Wc, ".1f", "kN")
r.kv("weight with the cover soil", Wf, ".1f", "kN")
r.kv("uplift at the 100-year flood table (depth 1.07 m)", Uf, ".1f", "kN")
r.kv("flotation factor W/U", Wf / Uf, ".4f")
# the flood level is an estimate: its note in Chapter 42 prints se and truth
se100 = c.hnote_num(42, "flood.level_100a_ML", r"standard error ([0-9.]+) m")
truth100 = c.hnote_num(42, "flood.level_100a_ML", r"truth of the generator ([0-9.]+) m")
zt = RFg - truth100
dryt = min(max(zt, 0.0), cover)
Wt = Wc + (gm * dryt + gs * (cover - dryt)) * area
FSt = Wt / (m.GW * (zb - zt) * area)
r.kv("flood level se (Chapter 42 note)", se100, ".3f", "m")
r.kv("flood level generator truth (same note)", truth100, ".3f", "m")
r.kv("same tank, flood table at that truth: W/U", FSt, ".4f")
# hold-up
A0 = FW["we4_inventory_MBq"] * 1e6
C0 = A0 / v["sum"]
th = c.half_life_s("F-18") / 3600.0
thg = c.half_life_s("Ga-68") / 3600.0
r.kv("concentration if %.0f MBq of F-18 is washed in" % FW["we4_inventory_MBq"], C0, ".4e", "Bq/m3")
r.kv("F-18 hold time to the reference", m.holdup_time_h(th, C0, H["reference_Bq_per_m3"]), ".3f", "h")
r.kv("Ga-68 hold time", m.holdup_time_h(thg, C0, H["reference_Bq_per_m3"]), ".3f", "h")
r.kv("time to pump out at %.0f m3/h" % FW["we4_pump_m3_h"], v["design"] / FW["we4_pump_m3_h"], ".3f", "h")
r.kv("volume without the rain term", flow * dur / 1000 + sp, ".3f", "m3")
r.save(c.out("we4"))
c.publish(we4_depth=depth, we4_fw=v["firewater"], we4_rain=v["rain"], we4_sum=v["sum"], we4_design=v["design"], we4_Ain=Ain, we4_side=side, we4_W=Wf, we4_U=Uf,
          we4_FS=Wf / Uf, we4_hold=m.holdup_time_h(th, C0, H["reference_Bq_per_m3"]), we4_area=area, we4_zb=zb, we4_FS_truth=FSt, we4_se=se100)
