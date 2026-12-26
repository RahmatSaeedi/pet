"""Lesson d-sight: visual angle and character height, the console edge,
the hot-cell window field of view, display tilt."""
import math

import common as c
import model as m
from homayoun.report import Report

S = c.R("sight")
A = c.R("anthropometry")
B = c.R("body_ratios")
mf, sf, mm, sm, sh = (A["stature_f_mean_mm"], A["stature_f_sd_mm"], A["stature_m_mean_mm"],
                      A["stature_m_sd_mm"], A["share_f"])
th = S["min_arcmin"]
r = Report()
r.line("minimum character height for 20 arcmin at distance d:")
for d in (0.5, 0.8, 1.5, 3.0, 6.0):
    h = m.char_height(th, d)
    approx = d * th / 3437.7467707849
    r.line(f"  d={d:4.1f} m: h = {h * 1000:7.3f} mm  (small-angle {approx * 1000:7.3f})")
r.line("visual angle of a 5 mm character:")
for d in (0.5, 1.0, 2.0):
    r.line(f"  d={d:3.1f} m: {m.visual_angle_arcmin(0.005, d):6.2f} arcmin")
r.line()
r.kv("window: width", S["window_width_m"], ".2f", "m")
r.kv("window: thickness", S["window_thickness_m"], ".2f", "m")
r.kv("eye to near face", S["eye_to_window_m"], ".2f", "m")
fov = m.window_fov_deg(S["window_width_m"], S["eye_to_window_m"], S["window_thickness_m"])
r.kv("full field of view", fov, ".2f", "deg")
r.kv("same, thin glass t=0.05", m.window_fov_deg(S["window_width_m"], S["eye_to_window_m"], 0.05), ".2f", "deg")
r.kv("same, t=0.60", m.window_fov_deg(S["window_width_m"], S["eye_to_window_m"], 0.60), ".2f", "deg")
for a in (0.10, 0.25, 0.50):
    r.line(f"  eye at {a:4.2f} m: {m.window_fov_deg(0.60, a, 0.30):6.2f} deg")
w_needed = 2 * (0.25 + 0.30) * math.tan(math.radians(60 / 2))
r.kv("width for a 60 deg field at a=0.25, t=0.30", w_needed, ".3f", "m")
# visible width inside the cell at depth y beyond the eye
for y in (1.0, 1.5, 2.0):
    wv = 0.60 * y / (0.25 + 0.30)
    r.line(f"  visible width at depth {y:3.1f} m from eye: {wv:5.3f} m")
r.line()
# console edge
EF, SF_, EM, SM_ = (B[f"seated_eye_{q}_mm"] for q in ("f_mean", "f_sd", "m_mean", "m_sd"))
ch, cd = S["console_edge_height_m"], S["console_edge_depth_m"]
seat, D, lo_needed = S["seat_height_m"], S["display_distance_m"], S["lowest_row_m"]
r.line(f"console edge {ch} m high, {cd} m in front of the eye (horizontal);")
r.line(f"display wall at D={D} m; lowest visible height on the wall:")
for nm, mu, sd in (("women", EF, SF_), ("men", EM, SM_)):
    for lab, z in (("P5", -1.6449), ("P50", 0.0), ("P95", 1.6449)):
        e = seat + (mu + z * sd) / 1000
        r.line(f"  {nm:5s} {lab:3s}: eye {e:5.3f} m -> lowest visible {m.min_visible_height(e, ch, cd, D):6.3f} m")
e_req = (lo_needed - ch * D / cd) / (1 - D / cd)
r.kv("eye height needed to see down to the lowest row", e_req, ".3f", "m")
need = 1000 * (e_req - seat)
r.kv("that is above the seat", need, ".1f", "mm")
r.kv("mixed users who do not see it", m.mix_cdf(need, EF, SF_, EM, SM_, sh), ".4f")
r.kv("   women", m.Phi((need - EF) / SF_), ".4f")
r.kv("   men", m.Phi((need - EM) / SM_), ".4f")
# raising the lowest row by 0.1 m
e2 = ((lo_needed + 0.10) - ch * D / cd) / (1 - D / cd)
n2 = 1000 * (e2 - seat)
r.kv("lowest row raised by 0.10 m: eye above the seat", n2, ".1f", "mm")
r.kv("   mixed users who do not see it", m.mix_cdf(n2, EF, SF_, EM, SM_, sh), ".4f")
r.line()
r.line("tilt: eye 1.15 m high, displays 0.8 m away; foreshortening cos:")
for z in (1.35, 1.15, 0.95, 0.75, 0.55):
    dep = math.degrees(math.atan2(1.15 - z, 0.8))
    r.line(f"  z={z:4.2f}: depr {dep:6.2f} deg, tilt {90 - dep:6.2f}, flat cos {math.cos(math.radians(dep)):.4f}")
c.publish(sight_fov=fov, sight_char_08=m.char_height(th, 0.8), sight_e_req=e_req)
r.save(c.out("l_sight"))
