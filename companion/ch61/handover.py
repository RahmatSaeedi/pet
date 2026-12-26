r"""Chapter 61 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic
(tag m); each note is generated from the variables that compute the value and names each input's tag.
Inputs (register groups logi61 and ds10, A-1200 ... A-1215, tag c) are not published here; each key's source names only the inputs that key consumed.  NO
regulatory value, NO A1 or A2 value, NO category boundary appears: the classroom A-like values are
deliberately not published.  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch61", "expected", "handover.json")
# Per-key sources (D-936 refinement): a tag-m key names ONLY the inputs it consumed, generated here.
PART = {
    "lam": "F-18 half-life (nuclear data, tag a)",
    "gamma": "Chapter 32 gammaK.F-18 (tag m there)",
    "mu": "Chapter 34 atten.mu_Pb_511keV_total (tag m there)",
    "rho": "Chapter 34 lead density (nuclear data, tag a)",
    "pk": "register logi61.package (A-1200, tag c)",
    "dsp": "register logi61.dispatch (A-1204, tag c; unloading minutes read from Chapter 43, A-849, tag c)",
    "hosp": "register hospitals (A-010, tag c)",
    "rt": "register logi61.routes (A-1205, tag c)",
    "we": "register logi61.we_inputs (A-1212, tag c)",
    "fl": "register logi61.fleet (A-1206, tag c; van count and window read from Chapter 43, A-849, tag c)",
    "air": "register logi61.air (A-1207, tag c)",
    "drv": "register logi61.driver (A-1208, tag c)",
    "spl": "register logi61.spill (A-1209, tag c)",
    "bk": "register logi61.backup (A-1210, tag c; beta and backup probability read from Chapter 5, A-083, tag c)",
    "cus": "register logi61.custody (A-1211, tag c)",
    "late": "register logi61.late (A-1215, tag c)",
    "sh": "this chapter's photon count in a lead shell (companion/ch61/shell_mc.py; physics list of Chapter 33)",
    "res60": "Chapter 60 register pet60.hot_lab overfill_factor (A-1192, tag c)",
    "door58": "Chapter 58 line.activity_at_door_GBq (tag m there)",
    "eob58": "Chapter 58 register, activity of the running batch at end of bombardment (A-1621, tag c)",
    "cap": "register ds10.capacity (A-1214, tag c; dose per injection read from Chapter 43, A-849, tag c)",
    "ds": "this chapter's design-studio run (companion/ch61/ds10.py)",
    "c58": "Chapter 58 stage minutes and process efficiency (tag c)",
    "c29": "Chapter 29 liquid.F18.EOB_per_uA (tag m there)",
}
USES = {
    "package.lead_half_value_layer_511keV_mm": ("mu",),
    "package.cask_surface_rate_lower_bound_mSv_h": ("pk", "gamma", "mu"),
    "package.cask_transport_index_teaching": ("pk", "gamma", "mu"),
    "package.cask_lead_mass_kg": ("pk", "rho"),
    "decay.overfill_per_minute.F-18": ("lam",),
    "decay.overfill_factor.F-18.hospital_b": ("lam", "dsp", "hosp"),
    "decay.cask_ti_arrival_over_dispatch": ("lam", "dsp", "hosp"),
    "near.point_over_disc_minus_1_at_1m": ("pk", "gamma"),
    "ti.sum_over_exact_row_of_six_minus_1": ("pk", "gamma", "mu"),
    "route.time_best_over_activity_best_minus_1_alt_demand": ("lam", "rt", "we", "dsp"),
    "fleet.cask_pool_size_poisson_quantile": ("fl",),
    "air.breakeven_distance_km": ("air",),
    "driver.air_kerma_per_trip_uGy": ("pk", "gamma", "mu", "drv", "lam"),
    "driver.constant_rate_over_integrated_minus_1": ("pk", "gamma", "mu", "drv", "lam"),
    "spill.covered_area_m2": ("spl",),
    "spill.axial_rate_over_cask_rate_at_1m": ("pk", "gamma", "sh", "spl"),
    "backup.p_both_fail_per_day_common_cause": ("bk",),
    "custody.false_flag_probability_k2": ("cus",),
    "package.cask_surface_rate_with_scatter_mSv_h": ("pk", "gamma", "sh"),
    "package.cask_transport_index_with_scatter": ("pk", "gamma", "sh"),
    "driver.air_kerma_per_trip_with_scatter_uGy": ("pk", "gamma", "sh", "drv", "lam"),
    "delivery.lost_appointments_per_100_trips.exact_vial": ("late", "hosp", "lam"),
    "delivery.lost_appointments_per_100_trips.margin_20_min": ("late", "hosp", "lam"),
    "delivery.lost_appointments_per_100_trips.two_vans_independent": ("late", "hosp", "lam"),
    "delivery.delay_that_costs_second_appointment_min": ("hosp", "lam"),
    "delivery.common_delay_share_where_two_vans_equal_margin": ("late", "hosp", "lam"),
    "fleet.cask_pool_size_fixed_timetable": ("fl",),
    "door.injected_over_end_of_bombardment_three_hospitals": ("hosp", "eob58"),
    "door.spare_minutes_three_hospitals": ("hosp", "lam", "door58"),
    "door.spare_minutes_three_hospitals_with_vial_residue": ("hosp", "lam", "door58", "res60"),
    "delivery.lost_appointments_per_100_trips.first_van_30_min_earlier_independent": ("late", "hosp", "lam"),
    "delivery.lost_appointments_per_100_trips.first_van_30_min_earlier_same_delay": ("late", "hosp", "lam"),
    "ds10.eob_per_day_one_batch_over_twenty_batches": ("cap", "lam", "c58", "dsp", "hosp", "c29", "ds"),
    "ds10.eob_per_day_five_batches_GBq": ("cap", "lam", "c58", "dsp", "hosp", "c29", "ds"),
    "ds10.interface_rows_resolved": ("ds",),
}


def source_of(key):
    return "; ".join(PART[k] for k in USES[key]) + "; computed by this chapter (tag m)"

RET = c.RET


def build():
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": source_of(key), "retrieved": RET}

    LF, g, PK = c.LAM_F, c.GAMMA["F-18"], c.PK
    r_out = PK["R_out_cm"] / 100.0
    T = m.transmission(c.MU_PB, PK["pot_Pb_mm"])
    K1 = m.point_rate_uGy_h(g, PK["A_dispatch_MBq"], r_out + 1.0, T)
    Ks = m.point_rate_uGy_h(g, PK["A_dispatch_MBq"], r_out, T)
    mu_note = f"Chapter 34 atten.mu_Pb_511keV_total (tag m there) {c.MU_PB:.4f} per cm, narrow beam, no build-up, so a lower bound; Chapter 32 gammaK.F-18 (tag m there) {g:.6f}"
    put("package.lead_half_value_layer_511keV_mm", math.log(2.0) / (c.MU_PB / 10.0), "mm",
        f"ln2 / mu with mu = {c.MU_PB:.4f} per cm (Chapter 34 total, tag m there; coherent scattering included)")
    put("package.cask_surface_rate_lower_bound_mSv_h", Ks * PK["H_per_K"] / 1000.0, "mSv/h",
        f"{PK['A_dispatch_MBq']:.0f} MBq F-18 behind {PK['pot_Pb_mm']:.0f} mm of lead, {PK['R_out_cm']:.0f} cm from centre to surface (A-1200, c); {mu_note}; ambient dose equivalent over air kerma {PK['H_per_K']} Sv/Gy (c, U-604)")
    put("package.cask_transport_index_teaching", m.transport_index(K1 * PK["H_per_K"] / 1000.0), "1",
        f"100 x the rate at 1 m from the surface, same cask as the surface key; TEACHING definition, a lower bound, never a label; {mu_note}")
    rho = float(c.data.nuclear()["shield_attenuation"]["density_g_cm3"]["Pb"])
    r_in = PK["R_out_cm"] - PK["pot_Pb_mm"] / 10.0
    mass = 4.0 / 3.0 * math.pi * (PK["R_out_cm"] ** 3 - r_in ** 3) * rho / 1000.0
    put("package.cask_lead_mass_kg", mass, "kg",
        f"spherical shell, outer radius {PK['R_out_cm']:.0f} cm, wall {PK['pot_Pb_mm']:.0f} mm (A-1200, c), lead density {rho} g/cm3 (tag a, Chapter 34 data)")
    put("decay.overfill_per_minute.F-18", math.exp(LF) - 1.0, "fraction",
        f"exp(lambda) - 1 per minute, lambda {LF:.6f} per min from the F-18 half-life (tag a); exact, not first order")
    t_b = c.DSP["load_van_min"] + c.HOSP["h_b"][1]
    put("decay.overfill_factor.F-18.hospital_b", m.overfill(t_b, LF), "1",
        f"exp(lambda t), t = {t_b:.0f} min = van loading {c.DSP['load_van_min']:.0f} min (A-1204, c) + register travel time {c.HOSP['h_b'][1]} min (A-010, c); lambda tag a")
    ti_ratio = m.surv(t_b, LF)
    put("decay.cask_ti_arrival_over_dispatch", ti_ratio, "1",
        f"exp(-lambda t) for the same {t_b:.0f} min: the transport index of a fixed cask falls with the activity, so the classification is fixed at dispatch (lambda tag a)")
    put("near.point_over_disc_minus_1_at_1m", m.point_rate_uGy_h(g, PK["A_dispatch_MBq"], 1.0) / m.disc_axis_rate_uGy_h(g, PK["A_dispatch_MBq"], 0.10, 1.0) - 1.0, "fraction",
        f"point source over a uniform disc of radius 0.10 m, on the axis at 1 m; same A and Chapter 32 gammaK.F-18 (tag m there); base: the disc value")
    n_pk = 6
    sumTI = n_pk * m.transport_index(K1 / 1000.0)
    trueTI = m.transport_index(m.line_of_points_rate(g, PK["A_dispatch_MBq"] * T, n_pk, 0.30, r_out + 1.0) / 1000.0)
    put("ti.sum_over_exact_row_of_six_minus_1", sumTI / trueTI - 1.0, "fraction",
        f"sum of {n_pk} single transport indices over the exact inverse-square sum at the middle of a row (pitch 0.30 m, {c.PK['A_dispatch_MBq']:.0f} MBq each, same cask); base: the exact sum; {mu_note}")
    # route
    RT, DSP = c.RT, c.DSP
    stops = RT["stops"]
    idx = {k: i for i, k in enumerate(stops)}
    fc = {k: RT["from_campus_min"][i] for k, i in idx.items()}
    btw = {a: {b: RT["between_min"][idx[a]][idx[b]] for b in stops} for a in stops}
    dem = {k: c.WE["route_patients_alt"][i] * RT["dose_MBq_at_arrival"] for k, i in idx.items()}
    rows = m.best_order(stops, dem, fc, btw, DSP["unload_min_per_stop"], LF)
    tbest = min(rows, key=lambda x: x[1])
    put("route.time_best_over_activity_best_minus_1_alt_demand", tbest[0] / rows[0][0] - 1.0, "fraction",
        f"shipped activity of the time-minimal order over that of the activity-minimal order, demands {c.WE['route_patients_alt']} patients (A-1212, c) x {RT['dose_MBq_at_arrival']:.0f} MBq, {len(rows)} orders searched, service {DSP['unload_min_per_stop']:.0f} min; base: the activity-minimal order")
    # fleet
    put("fleet.cask_pool_size_poisson_quantile", m.poisson_quantile(c.FL["dispatches_per_day"] * c.FL["cask_turn_days"], c.FL["pool_quantile"]), "count",
        f"smallest n with P(Poisson({c.FL['dispatches_per_day'] * c.FL['cask_turn_days']:.2f}) <= n) >= {c.FL['pool_quantile']} (dispatches {c.FL['dispatches_per_day']}/d x turnaround {c.FL['cask_turn_days']} d, A-1206, c)")
    put("air.breakeven_distance_km", m.breakeven_km(c.AIR["f_road_min"], c.AIR["f_air_min"], c.AIR["v_road_km_h"], c.AIR["v_air_km_h"]), "km",
        f"(f_air - f_road)/(60/v_road - 60/v_air) with fixed minutes {c.AIR['f_road_min']:.0f} and {c.AIR['f_air_min']:.0f}, speeds {c.AIR['v_road_km_h']:.0f} and {c.AIR['v_air_km_h']:.0f} km/h (A-1207, c)")
    # driver
    d = r_out + c.DRV["d_cab_m"]
    dose = m.trip_dose_uGy(g, PK["A_dispatch_MBq"], T * c.DRV["T_cab"], d, c.DRV["trip_min"], LF)
    put("driver.air_kerma_per_trip_uGy", dose, "uGy",
        f"integral of the decaying rate over {c.DRV['trip_min']:.0f} min, driver {c.DRV['d_cab_m']} m from the package surface, cab transmission {c.DRV['T_cab']} (A-1208, c); air kerma, not an effective dose; {mu_note}; lambda tag a")
    put("driver.constant_rate_over_integrated_minus_1", dose_c := (m.point_rate_uGy_h(g, PK["A_dispatch_MBq"], d, T * c.DRV["T_cab"]) * c.DRV["trip_min"] / 60.0) / dose - 1.0, "fraction",
        "start rate x trip time over the decay-integrated dose; base: the integrated dose; same inputs as the key above")
    # spill
    SPL = c.SPL
    area = m.spill_area_m2(SPL["V_mL"], SPL["film_mm"])
    put("spill.covered_area_m2", area, "m2", f"V / h with V = {SPL['V_mL']:.0f} mL and film {SPL['film_mm']} mm (A-1209, c); the film thickness is the least certain input")
    put("spill.axial_rate_over_cask_rate_at_1m", m.disc_axis_rate_uGy_h(g, PK["A_dispatch_MBq"], m.disc_radius_m(area), 1.0) / c.values("lessons")["K1_scatter"], "1",
        f"rate at 1 m of the whole vial spilled as a disc over the rate at 1 m from the closed cask; base: the closed cask, scattered photons counted (shell_mc.py)")
    # backup
    BK = c.BK
    put("backup.p_both_fail_per_day_common_cause", m.p_both_fail(BK["p_main_day"], BK["p_backup_day"], BK["beta_common"]), "fraction",
        f"(1-beta) p1 p2 + beta min(p1,p2), p1 {BK['p_main_day']}, p2 {BK['p_backup_day']}, beta {BK['beta_common']} (A-1210, c); a beta-factor teaching model")
    # custody
    put("custody.false_flag_probability_k2", m.p_false_flag(2.0), "fraction",
        "erfc(2/sqrt(2)): probability a correct record shows |z| > 2 for a normal z (k = 2 is the reader's choice, A-1211, c)")
    # with scattered photons, delivery and the door
    SH = c.values("shell")["25"]
    LS, PZ = c.values("lessons"), c.values("puzzle")
    sn = "scattered photons counted: point source in the middle of a lead shell, coherent scattering, air and floor left out"
    put("package.cask_surface_rate_with_scatter_mSv_h", LS["S_scatter"], "mSv/h", f"same cask as the lower-bound key; {sn}; ambient dose equivalent taken as {PK['H_per_K']} Sv/Gy x air kerma, an approximation for scattered photons")
    put("package.cask_transport_index_with_scatter", LS["TI_scatter"], "1", f"100 x mSv/h at 1 m from the surface, same cask; {sn}; before the rounding up of the regulation; never a label")
    put("driver.air_kerma_per_trip_with_scatter_uGy", LS["drv_scatter"], "uGy", f"same trip as driver.air_kerma_per_trip_uGy; {sn}; transmission {SH['far']:.5f} against {SH['narrow']:.5f}")
    b0 = PZ["base_0.0"]
    rule = "hospital B, six patients of 250 MBq at injection, 90 min of road, all appointments slide with the delay, invented delays (A-1215, c)"
    put("delivery.lost_appointments_per_100_trips.exact_vial", b0["exact"][0], "count", rule)
    put("delivery.lost_appointments_per_100_trips.margin_20_min", b0["early"][0], "count", rule + "; the same number whether the 20 min are extra activity or an earlier departure")
    put("delivery.lost_appointments_per_100_trips.two_vans_independent", b0["two"][0], "count", rule + "; half of the exact activity in each van, delays independent")
    put("delivery.delay_that_costs_second_appointment_min", PZ["thr"][1], "min", "exact vial: any delay up to this one costs exactly one appointment; " + rule)
    put("delivery.common_delay_share_where_two_vans_equal_margin", PZ["break_even_common"], "fraction", f"beta: share of ALL days on which one cause sets the state of both vans (both on time, or both with one delay); on the other days the delays are independent.  For each van the same share of its delays has a common cause; at this value both vans are late from one cause on {PZ['common_days']:.1f} days in 100.  Above it two vans lose more than one van with the 20 min margin; " + rule)
    put("fleet.cask_pool_size_fixed_timetable", LS["pool"]["fixed"], "count", f"{c.FL['dispatches_per_day']:.0f} casks leave every day, each is back after 2 or 3 days with probability 1/2 (mean {c.FL['cask_turn_days']}, A-1206, c): 12 + Binomial(6, 1/2) are away in the evening; smallest pool enough on at least 95 % of days.  Assumes that every cask comes back independently and before the vans of that day leave: {LS['pool']['together']} if the casks of one day come back together, {LS['pool']['after_dispatch']} if they arrive after the vans have left")
    put("door.injected_over_end_of_bombardment_three_hospitals", LS["injected_over_eob"], "fraction", "18 injections of 250 MBq over the 45.5 GBq of Chapter 58's running batch at end of bombardment")
    put("door.spare_minutes_three_hospitals", LS["spare_min"], "min", "log2(activity at the door / activity the three hospitals need on leaving) x half-life; 40, 90 and 160 min of road; NOTHING left in vials or syringes, see the next key")
    put("door.spare_minutes_three_hospitals_with_vial_residue", LS["spare_min_residue"], "min", "the same with the need multiplied by the overfill factor of Chapter 60 (A-1192, c: 15 % for what stays in vials and syringes); negative: the batch has no margin for a late van")
    put("delivery.lost_appointments_per_100_trips.first_van_30_min_earlier_independent", PZ["joined"]["30"]["independent"][0], "count", rule + f"; two vans, the first vial only for patients 1 to 3 leaves 30 min earlier, the second at the planned hour, {100 * PZ['joined']['30']['extra']:.1f} % more activity than the exact vial; delays independent")
    put("delivery.lost_appointments_per_100_trips.first_van_30_min_earlier_same_delay", PZ["joined"]["30"]["same"][0], "count", rule + "; the same plan, both vans always with one delay")
    # DS
    ds = json.load(open(os.path.join(ROOT, "companion", "ch61", "expected", "ds10.json"), encoding="utf-8"))
    ch = ds["chain"]
    rows = ch["rows"]
    put("ds10.eob_per_day_one_batch_over_twenty_batches", ch["ratio_1_to_20"], "1",
        f"EOB activity needed for {c.DSC['doses_per_day']} doses of {c.DSC['dose_MBq_at_injection']:.0f} MBq given one every 30 min, served from one batch over that for twenty batches of one; the ratio shows only the DECAY WHILE THE MEDICINE WAITS for its patient (it is 1 if all are injected at once), it does not compare two plans of work: twenty batches also mean twenty syntheses and tests (A-1214, c; Chapter 58 stage minutes tag c, process efficiency tag c; Chapter 29 EOB per uA tag m there)")
    put("ds10.eob_per_day_five_batches_GBq", rows[3][4], "GBq",
        f"five batches of four doses, {c.DSC['dose_MBq_at_injection']:.0f} MBq each at injection, overfill to the closing time from {ch['t0']:.0f} min, lab chain 65 min, efficiency and other loss (A-1214, c)")
    put("ds10.interface_rows_resolved", ds["icd_ok"], "count", f"interface rows of {ds['icd_n']} whose producer key was found in a published hand-over at run time; {ds['icd_pend']} pending; the rows that read Chapter 60 are read by name from its hand-over, which are unchanged in Chapter 60's final hand-over (U-606 closed; Chapter 60 text not read, Little's law is an identity there, not validated)")
    out.update(json.load(open(os.path.join(ROOT, "companion", "ch61", "expected", "ds10_keys.json"), encoding="utf-8")))     # written by ds10_turn.py
    return out


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    print(len(d), "keys")
