"""Lesson d-eff: effective stress when the water table moves."""
import common as c
import model as m
from homayoun.report import Report

L = c.R("soil_layers")
GWt = m.GW
r = Report()
r.line("effective vertical stress at clay mid-depth z = 9 m for several water tables")
r.line("  zw m   sigma_v    u        sigma_v'   change vs 2 m")
base = m.stress_profile(L, 9.0, 2.0)[2]
vals = {}
for zw in (0.0, 1.0, 2.0, 4.0, 6.0):
    sv, u, se = m.stress_profile(L, 9.0, zw)
    vals[zw] = se
    r.line(f"  {zw:4.1f}  {sv:8.2f}  {u:7.2f}  {se:9.2f}  {se - base:+9.2f}")
r.line()
r.line("lowering the table 4 m (2 -> 6 m): gain = gamma_w dz minus the weight lost")
sv0, u0, s0 = m.stress_profile(L, 9.0, 2.0)
sv1, u1, s1 = m.stress_profile(L, 9.0, 6.0)
r.kv("pore pressure drop", u0 - u1, ".3f", "kPa")
r.kv("total stress change", sv1 - sv0, ".3f", "kPa")
r.kv("effective stress change", s1 - s0, ".3f", "kPa")
gs = m.unit_weights(L["Gs"][1], L["e"][1])
gm = m.layer_gamma(L, 1, False)
r.kv("sand: gamma_moist - gamma_sat over 4 m", (gm - gs["gamma_sat"]) * 4.0, ".3f", "kPa")
r.kv("check: total change + pore-pressure drop", (sv1 - sv0) + (u0 - u1), ".3f", "kPa")
r.line()
r.line("effective stress at 9 m when the table rises to the grade (flood):")
r.kv("sigma_v' at 9 m with the table at grade", vals[0.0], ".3f", "kPa")
r.kv("fraction of the design value", vals[0.0] / base, ".4f")
r.save(c.out("l_d_eff"))
c.publish(se9_zw0=vals[0.0], se9_zw2=base, se9_zw6=vals[6.0], dse_lower4=s1 - s0, du_lower4=u0 - u1)
