"""Chapter 34 hand-over (D-929 schema): {value, unit, note, tag, source, retrieved}.

Every key is a value this chapter COMPUTED from its own inputs, so every tag is
authored as "m" (D-936); each note names the inputs and their own tags and is
GENERATED from the same variables that compute the value (D-929b). The
fictional goals of A-660 are inputs, never outputs: keys that depend on a goal
say so in the note, and carry the goal in the note, not in the name.
Key names say WHICH object or basis (D-932b), never a magnitude.
Writes expected/handover.json. Gamma F-18 is NOT published here (D-942): read Chapter 32 gammaK.F-18
"""
from __future__ import annotations

import json
import math
import os

import common as c
from common import data, m, ROOT
import l_suite as ls
import l_vault as lv
import l_hot as lh
import we1_uptake as w1

JSON = os.path.join(ROOT, "companion", "ch34", "expected", "handover.json")
RETRIEVED = "2026-12-24"
SRC = "Chapter 34 model (companion/ch34)"


def build() -> dict:
    out = {}

    def put(key, value, unit, note, tag="m", source=SRC):
        assert note and source and RETRIEVED and tag in ("a", "b", "c", "m")
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": RETRIEVED}

    up = c.UP
    g = c.GAMMA
    for mat, name in (("Pb", "lead"), ("concrete", "ordinary concrete"), ("W", "tungsten")):
        put(f"atten.mu_{mat}_511keV_total", m.mu_lin(mat), "1/cm",
            f"TOTAL linear attenuation coefficient of {name} at 511 keV, coherent (Rayleigh) scattering "
            "INCLUDED (Ch 33 attenuation.*.mu_per_cm_no_coherent excludes it and is 7.8 % lower for lead; both are "
            f"correct, do not align them): NIST mu/rho (a) log-log "
            f"interpolated between 0.5 and 0.6 MeV times NIST density {m.density(mat)} g/cm3 (a)",
            source="NIST XrayMassCoef (Hubbell and Seltzer), read 2026-12-03; " + SRC)
    t = up["uptake_min"]
    put("decay.Rt_uptake", m.time_avg_factor(t), "-",
        f"time-averaged decay factor (1-exp(-lam t))/(lam t) of F-18 for an uptake of {t:.0f} min; "
        f"half-life {data.half_life('F-18', 'min')} min (a, ENSDF)")
    put("decay.tau_F18", m.tau_h(), "h",
        f"mean life of F-18 from half-life {data.half_life('F-18', 'min')} min (a, ENSDF)")
    f_b = c.FB
    pv = g * c.A_FDG * f_b * m.time_avg_factor(t) * t / 60.0
    put("uptake_room.dose_per_visit_at_1m", pv, "uSv",
        f"dose per patient visit at 1 m: Gamma (m) x f_b {f_b} (b, TG-108 as quoted in Alfuraih 2021) x A0 {c.A_FDG:.0f} MBq (c, A-008) "
        f"x R_t x {t:.0f} min")
    n2 = ls.visits(2)
    put("uptake_room.D1_annual_at_1m", ls.annual_unshielded_mSv(n2), "mSv/a",
        f"unshielded dose a year at 1 m from one uptake room: {n2:.0f} visits per room per "
        f"year ({up['scanners_now']} scanners x {up['patients_per_scanner_day']} patients/day over "
        f"{up['rooms']} rooms x {up['days_per_year']} d; c, A-002, A-005, A-007, A-662) x dose per visit")
    put("scan_room.D1_annual_at_1m", ls.scan_d1(), "mSv/a",
        f"unshielded dose a year at 1 m from one scan room: {up['patients_per_scanner_day']} "
        f"patients/day x {up['days_per_year']} d, window {up['uptake_min'] + up['setup_min']:.0f}"
        f"-{up['uptake_min'] + up['setup_min'] + up['scan_min']:.0f} min after injection (c)")
    d, p = c.GEO["d_wall_m"], c.P_B
    d1, b, x = w1.barrier(p, d, 1.0)
    basis = (f"goal P {p} mSv/a (c, fictional register J-0, A-660), d {d} m, T 1, U 1, "
             f"D1 {d1:.3f} mSv/a (m)")
    put("barrier.uptake_room.B_required", b, "-", f"transmission required by Eq. chain: {basis}")
    put("barrier.uptake_room.Pb_narrow_mm", x[0], "mm",
        f"narrow-beam lead thickness (lower bound): {basis}")
    put("barrier.uptake_room.Pb_slabMC_mm", x[1], "mm",
        f"lead thickness from this chapter's transmission curve (Chapter 33 wall program, coherent scattering left out, "
        f"{c.r('mc_settings')['histories']} histories per thickness): {basis}. Until 2026-12-24 the program counted coherent scattering as absorption")
    put("barrier.uptake_room.Pb_Archer_mm", x[2], "mm",
        f"lead thickness from the Archer form with the AAPM TG-108 parameters as printed by Oumano et al. 2025 "
        f"(b, secondary source): {basis}")
    put("barrier.curve.concrete_TVL_narrow", m.tvl("concrete"), "cm",
        "narrow-beam tenth-value layer of ordinary concrete at 511 keV, ln10/mu")
    cs, i_ua, q = lv.source()
    put("vault.neutron_rate_no_wall", m.vault_dose_rate_mSv_h(q, cs["h_pSv_cm2"], cs["r_in_m"], 0.0,
                                                               cs["lambda_cm"]), "mSv/h",
        f"neutron ambient dose-equivalent rate at {cs['r_in_m'] + 0.3:.1f} m with no wall: "
        f"Q {q:.3g} n/s = Chapter 32 {lv.K_ALL} (b; water alone, no foil, body or collimator) x {i_ua:.0f} uA (c), "
        f"h* {cs['h_pSv_cm2']:.0f} pSv cm2 (ICRP 74 table folded with the published spectrum, rounded)")
    put("vault.wall_concrete.zone_a", lv.wall_thickness(q, cs, c.P_A, 1.0), "cm",
        f"concrete for annual dose = goal {c.P_A} mSv/a (c, J-0), T 1, "
        f"{cs['beam_hours_per_year']:.0f} h/a, lambda {cs['lambda_cm']} cm (c, declared teaching value for neutrons and capture gammas together; the measured length scaled "
        f"to our density is {lv.lambdas_scaled()['measured, scaled, low']:.1f} to {lv.lambdas_scaled()['measured, scaled, high']:.1f} cm, for which the dose behind this wall is "
        f"{lv.wrong_lambda(lv.wall_thickness(q, cs, c.P_A, 1.0), lv.lambdas_scaled()['measured, scaled, low']):.1f} to "
        f"{lv.wrong_lambda(lv.wall_thickness(q, cs, c.P_A, 1.0), lv.lambdas_scaled()['measured, scaled, high']):.1f} times the goal)")
    put("vault.wall_concrete.zone_b", lv.wall_thickness(q, cs, c.P_B, 1.0), "cm",
        f"same, goal {c.P_B} mSv/a (c, J-0)")
    rate = lambda lam: m.vault_dose_rate_mSv_h(
        q, cs["h_pSv_cm2"], cs["r_in_m"], lv.wall_thickness(q, cs, c.P_A, 1.0), lam)
    put("vault.dose_factor_lambda_plus20pct", rate(cs["lambda_cm"] * 1.2) / rate(cs["lambda_cm"]),
        "-", "dose rate outside the zone-a wall built for the nominal lambda, if the true lambda "
        f"is 20 % larger than {cs['lambda_cm']} cm: ratio to the nominal rate")
    ss = c.r("self_shielded")
    put("self_shielded.annual_at_point", lv.self_shielded_annual_mSv(ss, cs["beam_hours_per_year"]),
        "mSv/a", f"annual dose from a vendor leakage figure {ss['leak_uSv_per_h_at_1m']} uSv/h at 1 m "
        f"(c, A-667, U-334) at {ss['r_to_point_m']} m, {cs['beam_hours_per_year']:.0f} h/a, T 1")
    dp = c.r("dispensing")
    put("dispensing.finger_dose_per_syringe_unshielded",
        hand := m.hand_dose_uSv(g, dp["syringe_MBq"], dp["finger_distance_cm"] / 100.0, dp["handling_s"]),
        "uGy", f"photon air kerma to a finger from a point source {dp['syringe_MBq']:.0f} MBq at "
        f"{dp['finger_distance_cm']} cm for {dp['handling_s']:.0f} s (c, A-668); photons only, "
        "no beta")
    put("dispensing.tungsten_half_value_mm", math.log(2) / m.mu_lin("W") * 10, "mm",
        "ln2/mu of tungsten at 511 keV, narrow beam, no buildup")
    tr = c.r("transport")
    a1 = c.A_FDG * m.decay_factor(up["uptake_min"])
    put("transport.corridor_pass_dose", lh.corridor_pass(a1, tr["d_corridor_m"], tr["speed_m_s"], c.FB),
        "uSv", f"one pass of a patient with {a1:.1f} MBq at {tr['speed_m_s']} m/s past a person at "
        f"{tr['d_corridor_m']} m, infinite straight line, Gamma pi f_b A/(v d)")
    put("transport.lift_ride_dose", m.hand_dose_uSv(g, a1 * c.FB, tr["d_elevator_m"], tr["elevator_s"]),
        "uSv", f"one lift ride of {tr['elevator_s']:.0f} s at {tr['d_elevator_m']} m with "
        f"{a1:.1f} MBq (f_b included)")
    ws = c.r("waste_store")
    wy = sum(lh.waste_dose())
    put("waste_store.annual_no_wall", wy, "mSv/a",
        f"F-18 {ws['f18_deposit_GBq_per_day']} GBq/d plus Cu-64 {ws['cu64_deposit_GBq_per_week']} "
        f"GBq/week (c, A-670) at {ws['d_m']} m, integral A0 tau; Chapter 32 constants, Cu-64 with all lines above 30 keV")
    import l_stack as st
    rows = st.stack()
    cum = 1.0
    for _, f in rows:
        cum *= f
    put("stack.assumption_factor_uptake_room", cum, "-",
        "product of the share of planned patients that come, occupancy and average-distance factors (realistic/design), all (c, A-671)")
    return out


def load() -> dict:
    with open(JSON, encoding="utf-8") as fh:
        return json.load(fh)


def main():
    out = build()
    os.makedirs(os.path.dirname(JSON), exist_ok=True)
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    print(f"handover: {len(out)} keys written")
    for k, v in out.items():
        print(f"{k:46s} {v['value']:12.4g} {v['unit']}")


if __name__ == "__main__":
    main()
