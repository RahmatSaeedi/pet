r"""Chapter 60 hand-over: RESULTS only, six fields per key.  Every key is this book's own arithmetic (tag m);
each note AND each source is generated from the variables that compute the value (D-929(b)), so a key's
source names only what THAT key consumed.  The inputs of this chapter (register group pet60, A-1180 ...
A-1194) are tag c and live in the register, not here, and a raw register value is never republished as a
key (D-936(b)).  Nothing is a design value, a limit or an adequacy claim.  Raw strings only."""
import json
import math
import os

import numpy as np

import common as c
import fastday as fday
import model as m

JSON = os.path.join(c.ROOT, "companion", "ch60", "expected", "handover.json")
RET = "2026-12-04"
out = {}

PET = "pet.* register rows of Chapters 1 and 2 (c)"


def put(key, value, unit, note, srcs, tag="m"):
    """srcs: the list of inputs this key consumed; the source string is built from it and nothing else."""
    source = "Chapter 60 teaching model; inputs: " + "; ".join(srcs)
    out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag, "source": source, "retrieved": RET}


def hk(chapter, key):
    """One cross-chapter read: returns (value, source fragment) from the same variables."""
    return c.ho(chapter, key), f"Chapter {chapter} key {key} (m)"


P0 = c.base_params()
NS = c.PET_SCANNERS
SLOT = P0["interval"]
HOLD = P0["prep"] + P0["inject"] + P0["uptake"] + P0["clean"]
N_DAYS = int(c.DES["n_days"])
SEED = int(c.DES["seed"])
YRS = c.C34["days_per_year"]
A34_DAYS = "ch34.uptake_room days_per_year (A-662, c)"

# ---- capacity
real = m.patients_per_scanner_day(c.DAY_H, c.AVAIL, SLOT)
put("capacity.slots_per_scanner_day_real", real, "1/d",
    f"{c.DAY_H} h x {c.AVAIL} / ({c.ACQ} + {c.OVERHEAD}) min; all three read from the register (pet.* of Chapters 1 and 2, c)",
    [PET])
put("capacity.slack_min_per_scanner_day", c.DAY_H * 60 - math.floor(real) * SLOT, "min",
    f"{c.DAY_H * 60:.0f} min of the day less {math.floor(real)} whole slots of {SLOT:.0f} min (inputs pet.* of Chapters 1 and 2, c)",
    [PET])
# ---- rooms
put("rooms.little_mean_occupied", NS / SLOT * HOLD, "rooms",
    f"Little's law: {NS} scanners / {SLOT:.0f} min x hold {HOLD:.0f} min = prep {P0['prep']:.0f} + injection {P0['inject']:.0f} + "
    f"uptake {P0['uptake']:.0f} (pet_protocol, c) + cleaning {P0['clean']:.0f} (A-1180, c)",
    ["pet_protocol register row (c)", "A-1180 room times (c)", "pet.scanners (c)"])
put("rooms.erlang_b.6_rooms_poisson", m.erlang_b(NS / SLOT * HOLD, 6), "-",
    f"Erlang B at offered load {NS / SLOT * HOLD:.4f} Erlang, 6 rooms; a POISSON comparator, not the scheduled clinic (A-1180, c)",
    ["A-1180 room times (c)", "pet_protocol register row (c)"])
LONG = int(c.PUZ["long_days"])
for R in (5, 6):
    res = fday.summary(P0, R, LONG, SEED)
    w, ws = res["n"], res["se"]
    put(f"rooms.des.patients_waiting_per_day.R{R}", w, "1/d",
        f"simulated days (one pass, fastday.py), {LONG} days, seed {SEED}, {R} rooms, se {ws:.4f}; lateness sd {P0['lateness_sd']} min, "
        f"overhead cv {P0['overhead_cv']}, no-show {P0['no_show']} (A-1181, c; no-show read from pet.cancellation_rate, c)",
        ["A-1180 room times (c)", "A-1181 variability (c)", "A-1182 simulation basis (c)", "pet.cancellation_rate (c)"])
res6 = m.run_days(P0, int(c.DES["rooms_base"]), N_DAYS, SEED)
RB = int(c.DES["rooms_base"])
o, os_ = m.mean_se(res6["oow"])
put("rooms.des.share_outside_uptake_window", o, "-",
    f"share of patients whose injection-to-scan time exceeds {P0['window'][1]} min (tracer_menu window, read, a), {RB} rooms, "
    f"{N_DAYS} days, se {os_:.4f}; the delay is queueing at the scanner, not at the rooms (A-1180, A-1181, A-1182, c)",
    ["tracer_menu uptake window (a)", "A-1180 room times (c)", "A-1181 variability (c)", "A-1182 simulation basis (c)"])
lt, lts = m.mean_se(res6["late_min"])
put("rooms.des.last_scan_delay_min", lt, "min",
    f"mean delay of the last scan beyond its own planned end, {RB} rooms, {N_DAYS} days, seed {SEED}, se {lts:.3f} min; "
    f"interval = slot = {SLOT:.0f} min, so the plan has no slack between patients (A-1180, A-1181, A-1182, c)",
    ["A-1180 room times (c)", "A-1181 variability (c)", "A-1182 simulation basis (c)"])
pk, pks = m.mean_se(res6["peak"])
put("rooms.des.mean_daily_peak_in_use", pk, "rooms",
    f"{RB} rooms, {N_DAYS} days, seed {SEED}, se {pks:.4f} (A-1180, A-1181, A-1182, c)",
    ["A-1180 room times (c)", "A-1181 variability (c)", "A-1182 simulation basis (c)"])
use = res6["room_use_per_day"]
sc = float(np.mean(res6["scanned"]))
put("rooms.first_free.busiest_over_average", float(use.max()) / (sc / len(use)), "-",
    f"first-free rule, {len(use)} rooms, {N_DAYS} simulated days, seed {SEED}: busiest {use.max():.3f} patients/day over the average "
    f"{sc / len(use):.3f}; one run, no se is published for a ratio of a maximum over rooms (A-1180, A-1181, A-1182, c)",
    ["A-1180 room times (c)", "A-1181 variability (c)", "A-1182 simulation basis (c)"])
put("rooms.first_free.busiest_visits_per_year", float(use.max()) * YRS, "1/a",
    f"busiest room {use.max():.3f} patients/day x {YRS} d (days_per_year of ch34.uptake_room, c); simulation as above (A-1182, c)",
    ["A-1180 room times (c)", "A-1181 variability (c)", "A-1182 simulation basis (c)", A34_DAYS])
V34 = c.C34["scanners_now"] * c.C34["patients_per_scanner_day"] * YRS / c.C34["rooms"]      # the visits Chapter 34 built its wall for
ratio = float(use.max()) * YRS / V34
tvl, s_tvl = hk(34, "barrier.curve.concrete_TVL_narrow")
put("rooms.first_free.extra_concrete_cm", tvl * math.log10(ratio), "cm",
    f"first-order: Chapter 34's narrow-beam TVL {tvl:.3f} cm (m) x log10 of the load ratio {ratio:.3f} = {use.max() * YRS:.0f} over the {V34:.0f} "
    "visits per year of that wall (every slot filled); "
    "not a redesign of Chapter 34's wall",
    [s_tvl, "A-1182 simulation basis (c)"])
mu, s_mu = hk(34, "atten.mu_Pb_511keV_total")
put("rooms.first_free.extra_lead_mm", 10.0 * math.log(ratio) / mu, "mm",
    f"first-order: ln(load ratio {ratio:.3f}) / Chapter 34's total mu of lead {mu:.4f} /cm (m); buildup ignored; base {V34:.0f} visits per year",
    [s_mu, "A-1182 simulation basis (c)"])
# ---- area
net = m.net_area(c.AREAS, 6, 2, c.AF["per_scanner_rooms"], c.AF["extra_scanner_shared"])
gross = m.gross_area(net, c.AF["circulation"])
net3 = m.net_area(c.AREAS, 9, 3, c.AF["per_scanner_rooms"], c.AF["extra_scanner_shared"])
put("area.net_m2.two_scanners_six_rooms", net, "m2", "sum of the room areas of A-1184 (c) with 6 uptake rooms and 2 scanner trios",
    ["A-1184 room areas (c)", "A-1185 area factors (c)"])
put("area.gross_m2.two_scanners_six_rooms", gross, "m2", f"net {net:.1f} m2 x circulation {c.AF['circulation']} (A-1185, c)",
    ["A-1184 room areas (c)", "A-1185 area factors (c)"])
put("area.added_gross_m2.third_scanner_three_rooms", m.gross_area(net3, c.AF["circulation"]) - gross, "m2",
    "3 scanners and 9 rooms against 2 and 6; areas A-1184 and factor A-1185 (c)",
    ["A-1184 room areas (c)", "A-1185 area factors (c)"])
# ---- staff
S = c.STF
scanned = NS * P0["n_per_scanner"] * (1 - c.CANCEL)
direct = sum(v for k, v in S["tasks_min_per_patient"].items() if k != "console_slot")
hrs = (scanned * (direct + S["tasks_min_per_patient"]["console_slot"]) + sum(S["daily_fixed_min"].values())) / 60.0
seats, ppl = m.fte_required(hrs, S["shift_h"], S["productive_fraction"], S["operating_days"], S["working_days_per_fte"], S["extra_absence"])
put("staff.seats_on_shift", seats, "persons",
    f"{hrs:.3f} h of work per day over {S['shift_h']} h x {S['productive_fraction']} productive (A-1186, c); {scanned:.3f} patients per day (pet.*, c)",
    ["A-1186 staffing (c)", PET])
put("staff.fte_needed", ppl, "FTE",
    f"seats x {S['operating_days']} operating days / {S['working_days_per_fte']} working days per person x (1 + {S['extra_absence']}) (A-1186, c)",
    ["A-1186 staffing (c)", PET])
d0, s_d0 = hk(35, "dose.workflow.technologist_per_patient.unshielded")
a35, s_a35 = hk(35, "dose.workflow.technologist_annual.unshielded")
EK = a35 * 1000.0 / (d0 * c.C35_WF["patients_per_technologist_per_day"] * c.C35_WF["work_days"])
put("staff.collective_dose_bare_person_mSv", scanned * YRS * d0 * EK / 1000.0, "person mSv/a",
    f"{scanned * YRS:.0f} patients per year x Chapter 35's bare air kerma per patient {d0:.4f} uGy (m) x {EK:.3f} Sv/Gy (effective dose, from the front; ratio of two keys of Chapter 35); "
    "independent of how many people share the work",
    [s_d0, s_a35, PET, A34_DAYS])
# ---- hot lab
import l_hot as hd  # noqa: E402  (the hot-lab arithmetic lives in one place; its write is guarded)
for n in (1, 2, 3, 6):
    big, bld = hd.peaks(n)
    put(f"hotlab.peak_building_GBq.deliveries_{n}", bld, "GBq",
        f"vials plus injected patients, {n} deliveries of the day, lead {c.HOT['delivery_lead_min']} min before each block (A-1192, c); "
        "F-18 half-life from the book's data (a)",
        ["A-1192 hot-lab basis (c)", "F-18 half-life, data/nuclear-data.yml (a)"])
put("hotlab.largest_vial_GBq.deliveries_2", hd.peaks(2)[0], "GBq",
    f"two deliveries, overfill {c.HOT['overfill_factor']}, syringe {c.HOT['syringe_MBq_at_injection']:.0f} MBq at injection (A-1192, c)",
    ["A-1192 hot-lab basis (c)"])
# ---- services
heat = c.SVC["scanner_heat_kW"] + 3 * c.SVC["people_W_each"] / 1000.0 + c.SVC["lighting_W_per_m2"] * c.AREAS["scan_room"] / 1000.0
q = m.airflow_for_heat(heat, c.SVC["dT_supply_K"], c.SVC["rho_air"], c.SVC["cp_air_J_kgK"])
put("services.scan_room.airflow_for_heat_m3_s", q, "m3/s",
    f"{heat:.3f} kW over rho {c.SVC['rho_air']} x cp {c.SVC['cp_air_J_kgK']} x {c.SVC['dT_supply_K']} K (A-1189, c); the scanner heat "
    f"{c.SVC['scanner_heat_kW']} kW is our own assumption, not one of Chapter 52's three scanner powers",
    ["A-1189 services (c)", "A-1184 room areas (c)"])
put("services.scan_room.equivalent_ach", m.ach(q, c.AREAS["scan_room"] * c.AF["height_m"]), "1/h",
    f"airflow above over the volume {c.AREAS['scan_room'] * c.AF['height_m']:.0f} m3 (A-1184, A-1185, c); airflow (m) from A-1189 (c)",
    ["A-1189 services (c)", "A-1184 room areas (c)", "A-1185 area factors (c)"])
put("services.ups.energy_to_finish_scan_kWh", m.ups_energy_kWh(c.E52_WE5["scan_avg_kW"], c.SVC["scan_end_min"], c.SVC["ups_eta"], c.SVC["ups_dod"]), "kWh",
    f"Chapter 52's scanner average load {c.E52_WE5['scan_avg_kW']} kW (A-1039, c) for {c.SVC['scan_end_min']} min / "
    f"(eta {c.SVC['ups_eta']} x depth {c.SVC['ups_dod']}) (A-1189, c)",
    ["Chapter 52 elec.we_inputs.we5 scan_avg_kW (A-1039, c)", "A-1189 services (c)"])
# ---- data
put("vendor.archive_TB_per_year", scanned * YRS * (c.DATAV["pet_gb"] + c.DATAV["ct_gb"]) / 1000.0, "TB/a",
    f"{scanned * YRS:.0f} studies of {c.DATAV['pet_gb'] + c.DATAV['ct_gb']:.2f} GB (A-1190, c)",
    ["A-1190 data volume (c)", PET, A34_DAYS])
# ---- availability
REL = c.REL
for nm, f, mt, pn in (("run_to_failure", REL["failures_per_year"] * REL["rtf_failure_factor"], REL["mttr_days"], 0.0),
                      ("time_based_pm", REL["failures_per_year"], REL["mttr_days"], REL["pm_per_year"]),
                      ("contract", REL["failures_per_year"], REL["mttr_days"] * REL["contract_mttr_factor"], REL["pm_per_year"])):
    put(f"avail.scanner.renewal.{nm}", m.avail_renewal(f, mt, pn, REL["pm_days"]), "-",
        f"{f:.2f} failures/a, repair {mt:.2f} d, {pn:.0f} planned windows of {REL['pm_days']} d (A-1187, c)",
        ["A-1187 reliability (c)"])
absorb = REL["overtime_h"] * 60.0 / (c.ACQ + c.OVERHEAD)
for nm, f, mt, pn in (("time_based_pm", REL["failures_per_year"], REL["mttr_days"], REL["pm_per_year"]),):
    a = m.avail_renewal(f, mt, pn, REL["pm_days"])
    p = m.k_of_n(a, NS)
    lost = (p[1] * max(0.0, P0["n_per_scanner"] - absorb) + p[0] * NS * P0["n_per_scanner"]) * YRS
    put("avail.suite.lost_patients_per_year.time_based_pm", lost, "1/a",
        f"binomial states of {NS} equal independent scanners, overtime {REL['overtime_h']} h absorbs {absorb:.3f} patients/day (A-1187, c)",
        ["A-1187 reliability (c)", PET, A34_DAYS])
put("maint.backlog_days_to_clear.one_day_window", (P0["n_per_scanner"] - absorb) / (NS * absorb), "d",
    f"one scanner down for 1 day: {P0['n_per_scanner']} slots less {absorb:.3f} absorbed, cleared at {NS * absorb:.3f} patients/day (A-1187, c)",
    ["A-1187 reliability (c)", PET])
# ---- accessibility
A = c.ACC
put("access.scan_room.floor_pressure_kPa", m.floor_pressure_kPa(A["equipment_mass_t"], A["equipment_footprint_m2"]), "kPa",
    f"{A['equipment_mass_t']} t on {A['equipment_footprint_m2']} m2 (A-1188, c); a number to compare, not a bearing limit",
    ["A-1188 access (c)"])

if __name__ == "__main__":
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
r = c.Report()
r.kv("published keys", len(out), "d")
for k, v in out.items():
    r.line(f"{k[:50]:50s} {v['value']:.5g}"[:78])
c.save(r, "handover")
