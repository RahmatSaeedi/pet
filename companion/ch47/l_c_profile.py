"""Lesson c-profile: phase relations and the stress profile of the teaching site."""
import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
zw = L["z_water_m"]
r = Report()
r.line("phase relations (gamma_w = 9.81 kN/m3), Sr_above = %.2f above the table" % L["Sr_above"])
rows = []
for i, nm in enumerate(L["names"]):
    u = m.unit_weights(L["Gs"][i], L["e"][i], L["Sr_above"])
    rows.append([nm, L["Gs"][i], L["e"][i], u["n"], u["gamma_d"], u["gamma"], u["gamma_sat"], u["gamma_sub"]])
r.table(["layer", "Gs", "e", "n", "g_dry", "g_moist", "g_sat", "g_sub"], rows,
        ["s", ".2f", ".2f", ".3f", ".3f", ".3f", ".3f", ".3f"])
r.line()
r.line("stress profile, water table at %.1f m" % zw)
r.line("  z m   sigma_v   u      sigma_v'   by buoyant weights")
for z in (2.0, 6.0, 9.0, 12.0):
    sv, u, se = m.stress_profile(L, z, zw)
    # independent route: moist fill above the table, buoyant weights below it
    g1 = m.layer_gamma(L, 0, False)
    chk = g1 * zw
    for i in range(1, 4):
        a, b = max(L["top_m"][i], zw), min(L["bottom_m"][i], z)
        if b > a:
            chk += m.unit_weights(L["Gs"][i], L["e"][i])["gamma_sub"] * (b - a)
    r.line(f"  {z:4.1f}  {sv:8.2f}  {u:6.2f}  {se:8.2f}   {chk:8.2f}")
sv9, u9, se9 = m.stress_profile(L, 9.0, zw)
r.line()
r.kv("effective stress at clay mid-depth 9 m", se9, ".3f", "kPa")
r.kv("pore pressure there", u9, ".3f", "kPa")
r.kv("sigma_v at 9 m as sum of layers", sv9, ".3f", "kPa")
r.save(c.out("l_c_profile"))
c.publish(sv_eff_9m=se9, sv_9m=sv9, u_9m=u9, clay_gsat=m.unit_weights(L["Gs"][2], L["e"][2])["gamma_sat"],
          sand_gsub=m.unit_weights(L["Gs"][1], L["e"][1])["gamma_sub"])
