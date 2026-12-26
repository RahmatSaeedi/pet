r"""Worked examples 54-1 ... 54-6 (hand results checked here).  Raw strings.
Writes expected/we1.txt ... we6.txt and expected/we_values.json."""
import json
import math
import os

import common as c
import model as m
import zone
from homayoun.chapters import load as load_chapter
from homayoun.report import Report

V = {}
R = {}


def rep(k):
    R[k] = Report()
    return R[k]


# ---- WE 54-1: fire-load density of the radiopharmacy laboratory
r = rep("we1")
# [start: solve1]
inv = c.ROOM["rph_kg"]
load = m.fire_load_mj(inv, c.MAT)
dens = m.fire_load_density(inv, c.MAT, c.ROOM["rph_area_m2"])
# [end: solve1]
r.line("WE 54-1: fire-load density of the radiopharmacy laboratory")
for k, mass in inv.items():
    r.kv(f"{k}: {mass:.0f} kg x {c.MAT[k]:.0f} MJ/kg", mass * c.MAT[k],
         ".1f", "MJ")
r.kv("total fire load", load, ".1f", "MJ")
r.kv("floor area", c.ROOM["rph_area_m2"], ".1f", "m2")
r.kv("fire-load density", dens, ".2f", "MJ/m2")
r.kv("wood-equivalent mass per m2", dens / c.MAT["wood"], ".3f", "kg/m2")
for lab, f in (("wood -20 %", 0.8), ("wood +20 %", 1.2)):
    q = m.fire_load_density({**inv, "wood": f * inv["wood"]}, c.MAT,
                            c.ROOM["rph_area_m2"])
    r.kv(lab, q, ".2f", "MJ/m2")
    V[f"we1.{lab}"] = q
q_noeth = m.fire_load_density({**inv, "ethanol": 0.0}, c.MAT,
                              c.ROOM["rph_area_m2"])
r.kv("without the 12 kg of ethanol", q_noeth, ".2f", "MJ/m2")
r.kv("area 80 m2 instead of 60", load / 80.0, ".2f", "MJ/m2")
r.kv("burn time at the opening-limited rate", load * 1000.0 /
     m.vc_hrr_kw(c.K_IN, c.ROOM["rph_door_w_m"], c.ROOM["rph_door_h_m"],
                 c.OPEN["E_air_MJ_per_kg"]) / 60.0, ".2f", "min")
V.update({"we1.load": load, "we1.dens": dens, "we1.noeth": q_noeth,
          "we1.area80": load / 80.0})

# ---- WE 54-2: area/density demand, medium growth
r = rep("we2")
al = c.GROW["alpha_medium"]
# [start: solve2]
t_act, q_act = c.heat_act(al)
rad = m.open_radius(q_act, c.H_RPH, c.ACT_DT, c.PLUME["CT_far"])
area = math.pi * rad ** 2
heads = math.ceil(area / c.DET["spacing_m"] ** 2)
flow = m.sprinkler_demand_l_min(heads, c.SPR["density_L_min_m2"],
                                c.DET["spacing_m"])
demand = flow + c.SPR["hose_L_min"]
# [end: solve2]
r.line("WE 54-2: area/density demand of the toy room, medium growth")
r.kv("alpha (A-1060, medium)", al, ".4f", "kW/s2")
r.kv("first head opens at", t_act, ".2f", "s")
r.kv("fire size then", q_act, ".1f", "kW")
r.kv("radius with dT >= 48 K", rad, ".4f", "m")
r.kv("area inside it", area, ".2f", "m2")
r.kv("heads at 3 m x 3 m", area / 9.0, ".3f")
r.kv("heads, rounded up", heads, "d")
r.kv("sprinkler flow at 6 L/min/m2", flow, ".1f", "L/min")
r.kv("demand with the hose allowance", demand, ".1f", "L/min")
r.kv("volume in 60 min", demand * 60.0 / 1000.0, ".2f", "m3")
r.kv("ideal water at eta 0.5", m.absorb_kg_s(
    q_act, c.SPR["eta_ideal"], c.SPR["cw_kJ_kgK"], c.SPR["dT_water_K"],
    c.SPR["hfg_kJ_kg"]) * 60.0, ".3f", "L/min")
r.kv("demand / fast-growth demand", demand / 1202.0, ".4f")
tf, qf = c.heat_act(c.ALPHA)
r.kv("fast growth: heads", math.ceil(math.pi * m.open_radius(
    qf, c.H_RPH, c.ACT_DT, c.PLUME["CT_far"]) ** 2 / 9.0), "d")
V.update({"we2.t_act": t_act, "we2.q_act": q_act, "we2.rad": rad,
          "we2.area": area, "we2.heads": heads, "we2.flow": flow,
          "we2.demand": demand, "we2.volume60": demand * 0.06})

# ---- WE 54-3: contaminated fire-water retention
r = rep("we3")
m47 = load_chapter(47, "model")
FW = c.data.reg("gt.firewater")
RF = c.data.reg("gt.rainfall")
dur = FW["duration_min"]
depth = m47.idf(RF["idf_a_mm_h"], RF["idf_b_min"], RF["idf_c"], dur) \
    * dur / 60.0
# [start: solve3]
base = m47.retention_volume(FW["flow_L_min"], dur, depth,
                            FW["catchment_m2"], FW["runoff_C"],
                            FW["spill_m3"], FW["freeboard_fraction"])
mine = m47.retention_volume(demand, dur, depth, FW["catchment_m2"],
                            FW["runoff_C"], FW["spill_m3"],
                            FW["freeboard_fraction"])
# [end: solve3]
T18 = c.T("F-18")
inv_bq = FW["we4_inventory_MBq"] * 1e6
liq = c.data.reg("waste.liquid_streams")
plc = liq["discharge_placeholder_Bq_L"]


def hold(frac, vol_m3, level):
    conc = frac * inv_bq / (vol_m3 * 1000.0)
    return max(T18 * math.log2(conc / level) / 3600.0, 0.0), conc


r.line("WE 54-3: retention of contaminated fire water (demand of WE 54-2)")
r.kv("held: duration", dur, ".0f", "min")
r.kv("held: rain depth", depth, ".3f", "mm")
r.kv("held: catchment x runoff coefficient", FW["catchment_m2"] *
     FW["runoff_C"], ".1f", "m2")
r.kv("held: spill and margin", FW["spill_m3"], ".1f", "m3")
r.kv("fire water, Chapter 47 flow", base["firewater"], ".3f", "m3")
r.kv("fire water, this demand", mine["firewater"], ".3f", "m3")
r.kv("sum, Chapter 47 flow", base["sum"], ".3f", "m3")
r.kv("sum, this demand", mine["sum"], ".3f", "m3")
r.kv("design, Chapter 47 flow", base["design"], ".3f", "m3")
r.kv("design, this demand", mine["design"], ".3f", "m3")
r.kv("saving against Chapter 47", base["design"] - mine["design"], ".3f",
     "m3")
r.kv("saving, share of Chapter 47", (base["design"] - mine["design"]) /
     base["design"] * 100.0, ".2f", "%")
h1, c1 = hold(1.0, mine["sum"], 10.0)
h2, c2 = hold(1.0, mine["sum"], plc)
h3, c3 = hold(c.WATER["wash_fraction"], mine["sum"], plc)
r.kv("hold, all washed, 10 Bq/L", h1, ".3f", "h")
r.kv("hold, all washed, 1000 Bq/L", h2, ".3f", "h")
r.kv("hold, 10 % washed, 1000 Bq/L", h3, ".3f", "h")
r.kv("concentration, all washed", c1, ".2f", "Bq/L")
r.kv("concentration, 10 % washed", c3, ".2f", "Bq/L")
r.kv("pump 10 m3/h, water vol (no freeboard)", mine["sum"] / 10.0,
     ".3f", "h")
V.update({"we3.fire_base": base["firewater"], "we3.fire_mine":
          mine["firewater"], "we3.sum_mine": mine["sum"],
          "we3.design_mine": mine["design"], "we3.design_base":
          base["design"], "we3.save": base["design"] - mine["design"],
          "we3.h1": h1, "we3.h2": h2, "we3.h3": h3, "we3.c1": c1,
          "we3.c3": c3, "we3.pump": mine["sum"] / 10.0})

# ---- WE 54-4: egress, medium growth
r = rep("we4")
E = c.EGR
ts = m.smoke_detector_time(al, c.DET["smoke_Q_kW"], c.H_RPH, c.DET["r_m"],
                           c.PLUME)
# [start: solve4]
rset = (ts + E["t_alarm_s"] + E["t_premove_s"]
        + m.travel_time(E["path_m"], E["walk_m_s"])
        + m.door_queue(E["people"], E["flow_per_m_s"], E["door_w_m"]))
trace = zone.run(c.room(), dict(alpha=al, Q_max=None), t_end=200.0, dt=0.1, trace=True)["rows"]
aset = zone.time_to(trace, c.SMOKE["z_tenable_m"])
# [end: solve4]
r.line("WE 54-4: egress against the smoke layer, medium growth")
r.kv("smoke detection", ts, ".2f", "s")
r.kv("alarm + pre-movement", E["t_alarm_s"] + E["t_premove_s"], ".1f", "s")
r.kv("walking", m.travel_time(E["path_m"], E["walk_m_s"]), ".2f", "s")
r.kv("door queue", m.door_queue(E["people"], E["flow_per_m_s"],
     E["door_w_m"]), ".2f", "s")
r.kv("time needed", rset, ".2f", "s")
r.kv("layer at 2.0 m (closed room)", aset, ".2f", "s")
r.kv("available minus needed", aset - rset, ".2f", "s")
r.kv("closed solution instead of the zone model", m.layer_time_closed(al, c.A_RPH, c.H_RPH, 2.0, c.RHO_A,
     c.SMOKE["c_plume"], c.SMOKE["convective_fraction"]), ".2f", "s")
r.kv("premove 60 -> 30 s: margin", aset - (rset - 30.0), ".2f", "s")
r.kv("walk speed 1.2 -> 0.8 m/s: travel", m.travel_time(
    E["path_m"], 0.8), ".2f", "s")
r.kv("monitor in the path (8 x 20 s): margin", aset - rset -
     m.monitor_queue(E["people"], E["monitor_s_per_person"]), ".2f", "s")
V.update({"we4.ts": ts, "we4.rset": rset, "we4.aset": aset,
          "we4.margin": aset - rset, "we4.margin_mon": aset - rset - 160.0})

# ---- WE 54-5: exhaust flow needed to hold 25 Pa
r = rep("we5")
PR = c.PRES
q_fire, dp_ = 500.0, PR["cascade_dP_Pa"]
A2 = c.NET51["A_corr_lab_m2"] + c.NET51["A_lab_out_m2"]
# [start: solve5]
ve = m.expansion_flow(q_fire, c.GAM, c.P0, c.SHARE)
v_in = m.leak_vdot(dp_, c.CD51, A2, c.RHO_A)
need = ve + v_in
# [end: solve5]
r.line("WE 54-5: exhaust flow that keeps a room 25 Pa below its neighbours")
r.kv("expansion flow of 500 kW, share 0.3", ve, ".4f", "m3/s")
r.kv("cold air drawn in at 25 Pa", v_in, ".4f", "m3/s")
r.kv("exhaust flow needed", need, ".4f", "m3/s")
r.kv("Chapter 51 exhaust of this room", c.FAN, ".4f", "m3/s")
r.kv("needed / present", need / c.FAN, ".2f")
r.kv("mean rise of the gas drawn", c.SHARE * q_fire / (v_in * c.RHO_A * c.OPEN["cp_air_kJ_kgK"]), ".0f", "K")
r.kv("gaps half as large: needed", ve + v_in / 2, ".4f", "m3/s")
r.kv("share 0.1 and 0.4: needed", f"{ve / 3 + v_in:.4f}, {ve * 4 / 3 + v_in:.4f}", "", "m3/s")
r.kv("fire 1000 kW: needed", 2 * ve + v_in, ".4f", "m3/s")
V.update({"we5.ve": ve, "we5.vin": v_in, "we5.need": need, "we5.ratio": need / c.FAN, "we5.half": ve + v_in / 2,
          "we5.dt": c.SHARE * q_fire / (v_in * c.RHO_A * c.OPEN["cp_air_kJ_kgK"]), "we5.lo": ve / 3 + v_in, "we5.hi": ve * 4 / 3 + v_in,
          "we5.q1000": 2 * ve + v_in})

# ---- WE 54-6: suppression choice with other weights
r = rep("we6")
names = list(c.SCORE["suppression_options"])
scores = c.SCORE["suppression_scores"]
# [start: solve6]
w_alt = [0.10, 0.20, 0.50, 0.20]
tot = {n: sum(a * b for a, b in zip(w_alt, scores[n])) for n in names}
# [end: solve6]
r.line("WE 54-6: the same matrix with other weights")
r.kv("weights sum", sum(w_alt), ".2f")
for n in names:
    r.kv(n, tot[n], ".3f")
r.line("top: " + max(tot, key=tot.get))
base_w = c.SCORE["suppression_w"]
tb = {n: sum(a * b for a, b in zip(base_w, scores[n])) for n in names}
r.kv("gap clean agent - inert gas, A-1078 weights", tb["clean agent"] -
     tb["inert gas"], ".3f")
r.kv("gap clean agent - inert gas, new weights", tot["clean agent"] -
     tot["inert gas"], ".3f")
r.kv("gap water mist - clean agent, new weights", tot["water mist"] -
     tot["clean agent"], ".3f")
V.update({f"we6.{n}": tot[n] for n in names})

if __name__ == "__main__":
    for k, rp in R.items():
        rp.save(c.out(k))
    with open(os.path.join(c.ROOT, "companion", "ch54", "expected",
                           "we_values.json"), "w", encoding="utf-8",
              newline="\n") as fh:
        json.dump(V, fh, indent=1, sort_keys=True)
        fh.write(chr(10))
