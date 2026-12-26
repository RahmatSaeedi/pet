r"""Lessons d-hot, e-staff, e-rotation, f-access, f-services, f-shield, g-vendor: the hot lab inventory
through the day, the staffing workload, the rotation arithmetic on Chapter 35's dose, accessibility
geometry, services (heat, air, UPS, pressure), the shielding hand-off and the vendor interface rows."""
import math

import numpy as np

import common as c
import model as m

NPD = c.base_params()["n_per_scanner"]
NS = c.PET_SCANNERS
YRS = c.C34["days_per_year"]
SLOT = c.ACQ + c.OVERHEAD

# ---------------------------------------------------------------- staffing
r = c.Report()
S = c.STF
scanned = NS * NPD * (1 - c.CANCEL)
direct = sum(v for k, v in S["tasks_min_per_patient"].items() if k != "console_slot")
console = S["tasks_min_per_patient"]["console_slot"]
fixed = sum(S["daily_fixed_min"].values())
# [start: staff]
hours_per_day = (scanned * (direct + console) + fixed) / 60.0
seats, people = m.fte_required(hours_per_day, S["shift_h"],
                               S["productive_fraction"],
                               S["operating_days"],
                               S["working_days_per_fte"], S["extra_absence"])
# [end: staff]
r.kv("patients scanned per day (mean)", scanned, ".3f")
r.kv("direct minutes per patient", direct, ".0f", "min")
r.kv("console minutes per patient", console, ".0f", "min")
r.kv("fixed minutes per day", fixed, ".0f", "min")
r.kv("workload", hours_per_day, ".3f", "h/day")
r.kv("seats on shift", seats, ".3f")
r.kv("people (FTE)", people, ".3f")
r.kv("roster factor 250/220 x 1.08", S["operating_days"] / S["working_days_per_fte"] * (1 + S["extra_absence"]), ".4f")
r.kv("register technologists per shift", c.TECHS, "d")
r.kv("register patients per technologist", c.PER_TECH, "d")
r.kv("scanned / patients-per-technologist", scanned / c.PER_TECH, ".3f")
r.kv("registered capacity (4 x 7)", c.TECHS * c.PER_TECH, "d", "patients/day")
r.line()
r.line("the busiest hour: two scanners at slots, injections every 22.5 min")
inj_rate = NS / SLOT * 60.0
peak_seats = NS * 1.0 * (console / SLOT) + inj_rate * direct / 60.0
r.kv("injection rate", inj_rate, ".3f", "per hour")
r.kv("seats in a busy hour", peak_seats, ".3f")
c.save(r, "l_staff")

# ---------------------------------------------------------------- rotation and dose (Chapter 35 by name)
r = c.Report()
d0 = c.ho(35, "dose.workflow.technologist_per_patient.unshielded")
ann_u = c.ho(35, "dose.workflow.technologist_annual.unshielded")
ann_3 = c.ho(35, "dose.workflow.technologist_annual.three_measures")
n35 = c.C35_WF["patients_per_technologist_per_day"] * c.C35_WF["work_days"]
EK = ann_u * 1000.0 / (d0 * n35)            # effective dose per air kerma, as Chapter 35 used it
d0 = d0 * EK                                # from here on: effective dose per patient, uSv
red = ann_3 / ann_u
n_year = scanned * YRS
r.kv("Chapter 35 air kerma per patient, bare", d0 / EK, ".4f", "uGy")
r.kv("effective dose per air kerma", EK, ".4f", "Sv/Gy")
r.kv("effective dose per patient, bare", d0, ".4f", "uSv")
r.kv("Chapter 35 annual, bare (7 x 250)", ann_u, ".3f", "mSv/a")
r.kv("check d0 x 7 x 250", d0 * n35 / 1000.0, ".3f", "mSv/a")
r.kv("three-measure ratio", red, ".4f")
r.kv("patients per year (this suite)", n_year, ".0f")
r.kv("collective dose, bare", n_year * d0 / 1000.0, ".2f", "person mSv")
r.kv("collective dose, three measures", n_year * d0 * red / 1000.0, ".2f", "person mSv")
r.line()
# [start: rotation]
rows = []
for N in range(1, 7):
    rows.append((N, n_year * d0 / N / 1000.0,
                 n_year * d0 * red / N / 1000.0, n_year / N / YRS))
# [end: rotation]
r.table(["N sharing", "bare mSv/a", "3 measures mSv/a", "patients/d each"],
        [list(x) for x in rows], ["d", ".2f", ".3f", ".2f"])
budget = c.data.reg("ch35.constraint_budget")
bud = budget["worker_constraint_mSv_per_a"] * budget["shares"]["pet_uptake_scanner"]
r.line()
r.kv("Chapter 35 worker constraint (teaching)", budget["worker_constraint_mSv_per_a"], ".1f", "mSv/a")
r.kv("share for uptake and scanner", budget["shares"]["pet_uptake_scanner"], ".2f")
r.kv("budget per person", bud, ".2f", "mSv/a")
r.kv("people for the budget, bare", n_year * d0 / 1000.0 / bud, ".2f")
r.kv("people for the budget, three measures", n_year * d0 * red / 1000.0 / bud, ".2f")
c.save(r, "l_rotation")

# ---------------------------------------------------------------- accessibility
r = c.Report()
A = c.ACC
r.kv("door clear, stretcher", m.door_clear_m(A["stretcher_w_m"], A["clearance_each_side_m"]), ".2f", "m")
r.kv("door clear, bed", m.door_clear_m(A["bed_w_m"], A["clearance_each_side_m"]), ".2f", "m")
r.kv("corridor: bed meets wheelchair", m.passing_corridor_m(A["bed_w_m"], A["wheelchair_w_m"], A["passing_clear_m"], A["clearance_each_side_m"]), ".2f", "m")
r.kv("corridor: two wheelchairs", m.passing_corridor_m(A["wheelchair_w_m"], A["wheelchair_w_m"], A["passing_clear_m"], A["clearance_each_side_m"]), ".2f", "m")
circle = math.pi / 4 * A["wheelchair_turn_diam_m"] ** 2
r.kv("turning circle area", circle, ".3f", "m2")
side = math.sqrt(c.AREAS["wc_active_each"])
r.kv("active WC side (square)", side, ".2f", "m")
r.kv("circle fits square WC?", str(A["wheelchair_turn_diam_m"] <= side))
r.kv("scan-room floor pressure, equipment", m.floor_pressure_kPa(A["equipment_mass_t"], A["equipment_footprint_m2"]), ".2f", "kPa")
r.kv("with patient + table rating", m.floor_pressure_kPa(A["equipment_mass_t"] + A["table_rating_kg"] / 1000.0, A["equipment_footprint_m2"]), ".2f", "kPa")
rho = 2300.0
t_floor = 0.30
r.kv("comparator: 30 cm concrete slab", rho * 9.80665 * t_floor / 1000.0, ".2f", "kPa")
# [start: hinge]
vload, hpull = m.hinge_load(A["lead_door_mass_kg"], A["lead_door_w_m"],
                            A["hinge_spacing_m"])
# [end: hinge]
r.kv("lead door: vertical load per hinge", vload, ".1f", "N")
r.kv("lead door: horizontal pull, upper hinge", hpull, ".1f", "N")
r.kv("lead door mass (assumed)", A["lead_door_mass_kg"], ".0f", "kg")
c.save(r, "l_access")

# ---------------------------------------------------------------- services
r = c.Report()
V = c.SVC
vol = c.AREAS["scan_room"] * c.AF["height_m"]
heat = V["scanner_heat_kW"] + 3 * V["people_W_each"] / 1000.0 + V["lighting_W_per_m2"] * c.AREAS["scan_room"] / 1000.0
# [start: heat]
q = m.airflow_for_heat(heat, V["dT_supply_K"], V["rho_air"], V["cp_air_J_kgK"])
n_ach = m.ach(q, vol)
# [end: heat]
r.kv("scan room volume", vol, ".1f", "m3")
r.kv("heat into the room", heat, ".3f", "kW")
r.kv("airflow to carry the heat", q, ".4f", "m3/s")
r.kv("equivalent air changes", n_ach, ".2f", "1/h")
r.kv("Chapter 51 example room_ach (A-1019)", c.V51["room_ach_per_h"], ".1f", "1/h")
r.kv("airflow at that rate in the scan room", c.V51["room_ach_per_h"] * vol / 3600.0, ".4f", "m3/s")
r.kv("which one is larger", "heat" if q > c.V51["room_ach_per_h"] * vol / 3600.0 else "air change")
hot_vol = c.AREAS["hot_lab"] * c.AF["height_m"]
r.kv("hot lab volume", hot_vol, ".1f", "m3")
q_hot = c.V51["room_ach_per_h"] * hot_vol / 3600.0
r.kv("hot lab flow at A-1019 rate", q_hot, ".4f", "m3/s")
gap = c.V51_OPEN["gap_area_m2"]   # Chapter 51 A-1002 owns the gap area; its own sample step is dP_gap_Pa (15 Pa)
leak = m.leak_flow(c.C43_CASC["discharge_coefficient"], gap, c.C43_CASC["step_Pa"], c.C43_CASC["air_density_kg_per_m3"])
leak51 = m.leak_flow(c.C43_CASC["discharge_coefficient"], gap, c.V51_OPEN["dP_gap_Pa"], c.C43_CASC["air_density_kg_per_m3"])
r.kv("pressure step (Chapter 43, A-847)", c.C43_CASC["step_Pa"], ".1f", "Pa")
r.kv("gap area (Chapter 51 A-1002)", gap, ".3f", "m2")
r.kv("leak at Chapter 43 step 12.5 Pa", leak, ".4f", "m3/s")
r.kv("leak at Chapter 51 sample step 15 Pa", leak51, ".4f", "m3/s")
r.kv("leak share of hot lab flow (12.5 Pa)", leak / q_hot, ".3f")
r.kv("leak share of hot lab flow (15 Pa)", leak51 / q_hot, ".3f")
r.line()
# the three scanner powers Chapter 52 holds, each a different quantity (A-1025, A-1039, A-1022)
other_heat = heat - V["scanner_heat_kW"]
ld = [x for x in c.E52_LOADS if x["id"] == "scanner"][0]
demand = ld["P_kW"] * ld["df"]
for lab, kw in (("idle A-1025", c.E52_SCN["P_idle_kW"]),
                ("ours A-1189", V["scanner_heat_kW"]),
                ("scan avg A-1039", c.E52_WE5["scan_avg_kW"]),
                ("list demand A-1022", demand),
                ("list connected A-1022", ld["P_kW"])):
    qq = m.airflow_for_heat(kw + other_heat, V["dT_supply_K"], V["rho_air"], V["cp_air_J_kgK"])
    r.kv(f"ACH, scanner {kw:.2f} kW, " + lab, m.ach(qq, vol), ".2f", "1/h")
q30 = c.V51["room_ach_per_h"] * vol / 3600.0
r.kv("scanner heat at which heat ACH equals A-1019", q30 * V["rho_air"] * V["cp_air_J_kgK"] * V["dT_supply_K"] / 1000.0 - other_heat, ".3f", "kW")
r.line()
# [start: ups]
kwh_scan = m.ups_energy_kWh(c.E52_WE5["scan_avg_kW"], V["scan_end_min"], V["ups_eta"], V["ups_dod"])
kwh_half_h = m.ups_energy_kWh(c.E52_WE5["scan_avg_kW"], c.E52_WE5["autonomy_h"] * 60.0, V["ups_eta"], V["ups_dod"])
# [end: ups]
r.kv("scanner average load (Chapter 52 WE 5)", c.E52_WE5["scan_avg_kW"], ".1f", "kW")
r.kv("scanner idle load (A-1025)", c.E52_SCN["P_idle_kW"], ".1f", "kW")
r.kv("scanner peak (A-1025)", c.E52_SCN["S_peak_kVA"], ".0f", "kVA")
r.kv("battery energy to finish a scan (20 min)", kwh_scan, ".3f", "kWh")
r.kv("battery energy for 0.5 h (Chapter 52's duration, OUR eta and DoD)", kwh_half_h, ".3f", "kWh")
r.kv("ratio", kwh_half_h / kwh_scan, ".3f")
r.kv("Chapter 52 class interruption times (s)", " ".join(str(x) for x in c.E52_CLS["t_int_s"]))
c.save(r, "l_svc")

# ---------------------------------------------------------------- shielding hand-off (Chapter 34 by name)
r = c.Report()
r.kv("Chapter 34 uptake wall, B required", c.ho(34, "barrier.uptake_room.B_required"), ".5f")
for k in ("Pb_narrow_mm", "Pb_slabMC_mm", "Pb_Archer_mm"):
    r.kv("Chapter 34 " + k, c.ho(34, "barrier.uptake_room." + k), ".2f", "mm")
r.kv("Chapter 34 uptake annual at 1 m", c.ho(34, "uptake_room.D1_annual_at_1m"), ".3f", "mSv/a")
r.kv("Chapter 34 scan room annual at 1 m", c.ho(34, "scan_room.D1_annual_at_1m"), ".3f", "mSv/a")
r.kv("scan room / uptake room", c.ho(34, "scan_room.D1_annual_at_1m") / c.ho(34, "uptake_room.D1_annual_at_1m"), ".4f")
r.kv("uptake-to-scan time ratio per visit", (c.UPTAKE) / (c.ACQ), ".3f")
r.kv("self-shield (Chapter 34 A-664)", c.data.reg("ch34.body")["self_shield"], ".2f")
r.kv("self-shield lower bound (Chapter 32)", c.ho(32, "patient.self_shield_factor.uncollided_lower"), ".4f")
r.kv("self-shield from TG-108 comparator (Ch 32)", c.ho(32, "patient.self_shield_factor.comparator_implied"), ".4f")
c.save(r, "l_shield")

# ---------------------------------------------------------------- vendor interface: data and rows
r = c.Report()
D = c.DATAV
study = D["pet_gb"] + D["ct_gb"]
per_year = scanned * YRS
tb_year = per_year * study / 1000.0
r.kv("study size (PET + CT)", study, ".2f", "GB")
r.kv("studies per year", per_year, ".0f")
r.kv("archive per year", tb_year, ".3f", "TB")
r.kv("archive over the retention", tb_year * D["retention_years"], ".2f", "TB")
r.kv("raw data kept (30 d, all patients)", scanned * D["raw_retention_days"] * D["raw_listmode_gb"] / 1000.0, ".3f", "TB")
rate = D["network_gbit_s"] * D["efficiency"] / 8.0
r.kv("effective network rate", rate, ".4f", "GB/s")
r.kv("time to send one study", study / rate, ".1f", "s")
r.kv("time to send one raw study", D["raw_listmode_gb"] / rate, ".1f", "s")
r.kv("peak studies per hour (2 scanners)", NS * 60.0 / SLOT, ".3f")
r.kv("network busy share, images", NS * 60.0 / SLOT * study / rate / 3600.0, ".5f")
c.save(r, "l_vendor")
