"""WE 44-2: maintenance access envelope and lifting-path check for generic
equipment (the magnet yoke half; the shield plug)."""
import math

import common as c
import model as m
from homayoun.report import Report

# [start: solve]
M = c.R("maintenance")
K = c.R("crane")
rho = c.density("concrete")
t_plug = c.hv(34, "vault.wall_concrete.zone_a") / 100.0
cl = M["clearance_m"]
a = M["corridor_a_m"]
g = 9.81
r = Report()
comps = {
    "plug": dict(L=t_plug, w=M["plug_w_m"], h=M["plug_h_m"],
                 mass=M["plug_w_m"] * M["plug_h_m"] * t_plug * rho),
    "yoke": dict(L=M["yoke_l_m"], w=M["yoke_w_m"], h=M["yoke_h_m"],
                 mass=M["yoke_mass_t"]),
}
apex = K["sling_half_spacing_m"] * math.tan(math.radians(K["sling_angle_deg"]))
r.line("check                       plug         yoke")
rowsd = {}
for nm, d in comps.items():
    L2, w2 = d["L"] + 2 * cl, d["w"] + 2 * cl
    lmax, _ = m.corner_lmax(a, a, w2)
    amin = (L2 + 2 * w2) / (2 * math.sqrt(2))
    need = (K["obstacle_m"] + K["clearance_m"] + d["h"] + apex
            + K["block_min_m"])
    T = m.sling_tension(d["mass"] * g, K["sling_angle_deg"])
    door = w2 <= M["door_w_m"] and d["h"] + 2 * cl <= M["door_h_m"]
    rowsd[nm] = dict(L2=L2, w2=w2, lmax=lmax, amin=amin, door=door,
                     need=need, margin=K["hook_height_max_m"] - need,
                     T=T, mass=d["mass"])
rows = [("mass t", "mass", ".3f"), ("L + 0.2 m", "L2", ".3f"),
        ("w + 0.2 m", "w2", ".3f"),
        ("L_max at corner m", "lmax", ".3f"),
        ("min corridor m", "amin", ".3f"),
        ("hook height needed m", "need", ".3f"),
        ("hook margin m", "margin", "+.3f"),
        ("leg tension kN", "T", ".2f")]
for lab, key, spec in rows:
    pl = format(rowsd["plug"][key], spec)
    yk = format(rowsd["yoke"][key], spec)
    r.line(f"{lab:<26} {pl:>10}   {yk:>10}")
for nm in ("plug", "yoke"):
    d = rowsd[nm]
    ok = ("FAILS", "passes")
    r.line(f"{nm}: corner {ok[d['lmax'] >= d['L2']]}, "
           f"door {ok[d['door']]}, hook {ok[d['margin'] >= 0]}")
r.line()
# what would repair the yoke at the corner: only a wider corridor
widen = rowsd["yoke"]["amin"] - a
r.kv("corridor widening needed for the yoke", widen, ".3f", "m")
# the longest yoke the corridor allows (w fixed)
Lmax = rowsd["yoke"]["lmax"] - 2 * cl
r.kv("longest yoke the corridor allows (w fixed)", Lmax, ".3f", "m")
# [end: solve]
c.publish(we2_plug_mass_t=rowsd["plug"]["mass"],
          we2_yoke_amin=rowsd["yoke"]["amin"],
          we2_yoke_margin=rowsd["yoke"]["margin"],
          we2_plug_margin=rowsd["plug"]["margin"])
r.save(c.out("we2"))
