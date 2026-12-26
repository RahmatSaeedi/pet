"""Lesson g-aircraft: aircraft-crash frequency, C = sum over classes of N * P * f * A.

N movements per year, P crash probability per movement (or per km), f the crash
density per km2 at the site, A the effective target area. All inputs are teaching
orders of magnitude (A-825); the product is a frequency of impact, not a risk.
"""
from __future__ import annotations

import math

import common as c
import model as m

Report = c.Report
A = c.AC


# [start: aircraft]
def impact_frequency(n, p, f_per_km2, area_m2):
    """C = N * P * f * A  [1/a]; f in 1/km2, A in m2 (converted to km2)."""
    return n * p * f_per_km2 * area_m2 * 1e-6
# [end: aircraft]


def main():
    r = Report()
    L, W, H, cot = A["L_m"], A["W_m"], A["H_m"], A["cot_phi"]
    r.line(f"target {L:.0f} x {W:.0f} m, height {H:.0f} m, cot(phi) = {cot}")
    rows = []
    areas = {}
    R = math.hypot(L, W)
    for nm, b, sk in (("airliner", A["span_airliner_m"], A["skid_airliner_m"]), ("general aviation", A["span_ga_m"], A["skid_ga_m"])):
        a_eff = m.effective_area(L, W, H, b, cot, sk)
        areas[nm] = a_eff
        rows.append([nm, b, sk, L * W, 2 * L * W * b / R, (b + R) * H * cot, (b + R) * sk, a_eff])
    r.line(f"diagonal R = {R:.2f} m (DOE-STD-3014 form, ORNL/TM-2018/778 Eqs. 1-3)")
    r.table(["class", "b", "S", "footprint", "wings", "shadow", "skid", "A_eff [m2]"], rows, ["s"] + [".0f"] * 7)
    r.line()
    rho, kap = A["ap_rho_km"], A["ap_kappa"]
    d = A["ap_dist_km"]
    g = math.exp(-d / rho) / rho
    f_ap = kap * g / (2 * math.pi * d)
    r.line(f"airport at {d} km: crash distance density g(r) = exp(-r/rho)/rho, rho = {rho} km")
    r.line(f"  g({d}) = {g:.5f} /km; f = kappa g/(2 pi r) = {f_ap:.4e} per km2 per crash (kappa = {kap})")
    c_ap = impact_frequency(A["ap_moves"], A["ap_p"], f_ap, areas["airliner"])
    f_ga = kap * math.exp(-A["ga_dist_km"] / rho) / rho / (2 * math.pi * A["ga_dist_km"])
    c_ga = impact_frequency(A["ga_moves"], A["ga_p"], f_ga, areas["general aviation"])
    dens_aw = A["aw_flights"] * A["aw_p_per_km"] / A["aw_width_km"]
    c_aw = dens_aw * areas["airliner"] * 1e-6
    r.line(f"airway: crash density N p / w = {dens_aw:.4e} per km2 per year")
    r.line()
    rows = [["airport, airliners", A["ap_moves"], A["ap_p"], f_ap, areas["airliner"], c_ap],
            ["airport, general av.", A["ga_moves"], A["ga_p"], f_ga, areas["general aviation"], c_ga],
            ["airway (per km2 form)", A["aw_flights"], A["aw_p_per_km"], dens_aw / (A["aw_flights"] * A["aw_p_per_km"]), areas["airliner"], c_aw]]
    r.table(["class", "N [1/a]", "P", "f [1/km2]", "A [m2]", "C [1/a]"], rows,
            ["s", ".0f", ".1e", ".3e", ".0f", ".3e"])
    tot = c_ap + c_ga + c_aw
    r.line(f"total C = {tot:.4e} per year; shares: " + ", ".join(f"{x / tot:.3f}" for x in (c_ap, c_ga, c_aw)))
    foot = L * W
    tot0 = sum(x * foot / a for x, a in ((c_ap, areas["airliner"]), (c_ga, areas["general aviation"]), (c_aw, areas["airliner"])))
    r.line(f"with the bare footprint instead of the effective area: {tot0:.3e}, i.e. {tot0 / tot:.3f} of the total "
           f"(airliner classes {foot / areas['airliner']:.3f}, light aircraft {foot / areas['general aviation']:.3f})")
    r.line(f"density averaged over all directions (kappa = 1): {f_ap / kap:.3e} per km2")
    r.line(f"cut-off used in the lesson as an illustration only: {c.SCR['cutoff_per_a']:.0e} per year; ratio C/cutoff = {tot / c.SCR['cutoff_per_a']:.2f}")
    r.line()
    r.line("each factor uncertain by a factor 3 up or down: range of the total")
    lo = tot / 3 ** 4
    hi = tot * 3 ** 4
    r.line(f"  four factors all low: {lo:.2e}; all high: {hi:.2e}; ratio {hi / lo:.0f}")
    r.line(f"  four independent factors, squares of the logarithms added: 3^sqrt(4) = {3 ** math.sqrt(4):.0f}")
    r.line("one factor at a time, effect on the total of the dominant class (airport airliners):")
    r.line("  halving the distance to the airport (7 km):")
    f7 = kap * math.exp(-7 / rho) / rho / (2 * math.pi * 7)
    c7 = impact_frequency(A["ap_moves"], A["ap_p"], f7, areas["airliner"])
    r.line(f"  f = {f7:.3e}, C(airport airliners) = {c7:.3e} (x{c7 / c_ap:.2f})")
    for nm, (ll, ww, hh) in {"footprint doubled in length": (2 * L, W, H), "height 40 m": (L, W, 40.0)}.items():
        a2 = m.effective_area(ll, ww, hh, A["span_airliner_m"], cot, A["skid_airliner_m"])
        r.line(f"  {nm}: A_eff = {a2:.0f} m2 (x{a2 / areas['airliner']:.2f})")
    c.publish(ac_Aeff_airliner=areas["airliner"], ac_Aeff_ga=areas["general aviation"], ac_f_ap=f_ap, ac_c_ap=c_ap,
              ac_c_ga=c_ga, ac_c_aw=c_aw, ac_total=tot, ac_total_footprint=tot0, ac_range=[lo, hi], ac_c7=c7)
    r.save(c.out("l_aircraft"))


if __name__ == "__main__":
    main()
