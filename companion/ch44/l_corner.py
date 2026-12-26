"""Lesson g-route: the largest component that can turn a right-angle corner,
the swept envelope, doors; components: the removable vault plug (thickness from
Chapter 34, NIST density) and a generic magnet yoke half (teaching value)."""
import math

import common as c
import model as m
from homayoun.report import Report

M = c.R("maintenance")
rho = c.density("concrete")                         # g/cm3, NIST (Chapter 34 overlay)
t_plug = c.hv(34, "vault.wall_concrete.zone_a") / 100.0   # m
cl = M["clearance_m"]
r = Report()
vol = M["plug_w_m"] * M["plug_h_m"] * t_plug
mass_t = vol * rho
r.kv("plug section", f"{M['plug_w_m']} x {M['plug_h_m']}", "", "m")
r.kv("plug thickness (Chapter 34 zone a)", t_plug, ".4f", "m")
r.kv("concrete density (NIST)", rho, ".3f", "g/cm3")
r.kv("plug volume", vol, ".4f", "m3")
r.kv("plug mass", mass_t, ".3f", "t")
r.kv("yoke half mass (teaching value)", M["yoke_mass_t"], ".1f", "t")
r.line()
a, b = M["corridor_a_m"], M["corridor_b_m"]
r.line("ladder (w = 0): closed form (a^(2/3)+b^(2/3))^(3/2) against the scan:")
for aa, bb in ((1.8, 1.8), (2.4, 3.0), (1.5, 3.0)):
    cf = m.ladder_closed(aa, bb)
    sc_, th = m.corner_lmax(aa, bb, 0.0)
    r.line(f"  a={aa} b={bb}: closed {cf:.5f}  scan {sc_:.5f}  at {math.degrees(th):.3f} deg")
r.line("  optimum tan(theta) = (a/b)^(1/3): " + f"{math.degrees(math.atan((2.4 / 3.0) ** (1 / 3))):.3f} deg for 2.4, 3.0")
r.line()
r.line(f"L_max for an object of width w, corridors a = b = {a} m:")
r.line("   w m   L_max m   theta deg   2*sqrt(2)*a - 2 w")
for w in (0.0, 0.5, 0.8, 1.1, 1.2, 1.5):
    lm, th = m.corner_lmax(a, b, w)
    r.line(f"  {w:4.2f}  {lm:8.3f}  {math.degrees(th):8.2f}   {2 * math.sqrt(2) * a - 2 * w:8.3f}")
r.line()
r.line("components with a clearance of 0.10 m on every side (L+0.2, w+0.2):")
r.line("component     L m    w m   L+0.2  w+0.2   L_max   passes   min corridor m")
comps = [("plug (flat)", t_plug, M["plug_w_m"]), ("yoke half", M["yoke_l_m"], M["yoke_w_m"])]
mins = {}
for nm, L, w in comps:
    L2, w2 = L + 2 * cl, w + 2 * cl
    lm, th = m.corner_lmax(a, b, w2)
    amin = (L2 + 2 * w2) / (2 * math.sqrt(2))
    mins[nm] = amin
    r.line(f"{nm:<12} {L:6.3f} {w:5.2f} {L2:6.3f} {w2:5.2f} {lm:7.3f}   {'yes' if lm >= L2 else 'no':>3}     {amin:7.3f}")
r.kv("largest minimum corridor (sets the route)", max(mins.values()), ".3f", "m")
# the yoke stood on its end: plan 1.40 x 1.10, height 2.40
Le, we, he = M["yoke_h_m"], M["yoke_w_m"], M["yoke_l_m"]
a_end = (Le + 2 * cl + 2 * (we + 2 * cl)) / (2 * math.sqrt(2))
r.kv("yoke on end: min corridor", a_end, ".3f", "m")
r.kv("yoke on end: height with clearance", he + 2 * cl, ".3f", "m")
r.kv("yoke on end fits the 2.50 m door height", he + 2 * cl <= M["door_h_m"])
r.line()
# brute-force geometric check for the plug at the critical angle
Lp, wp = t_plug + 2 * cl, M["plug_w_m"] + 2 * cl
lm, th = m.corner_lmax(a, b, wp)
r.kv("L_max for the plug envelope (formula)", lm, ".4f", "m")
margin = 0.12
ok_in = m.rect_fits_at_angle(lm - margin, wp, a, b, th, step=0.01)
ok_out = m.rect_fits_at_angle(lm + margin, wp, a, b, th, step=0.01)
r.kv("scan fits at L_max - 0.12 (critical angle)", ok_in)
r.kv("scan fits at L_max + 0.12 (critical angle)", ok_out)
allfit = all(m.rect_fits_at_angle(lm - margin, wp, a, b, math.radians(d), step=0.01) for d in (5, 20, 35, 60, 75, 85))
r.kv("scan: L_max - 0.12 fits at six other angles", allfit)
r.line()
dw, dh = M["door_w_m"], M["door_h_m"]
r.line("door 1.50 x 2.50 m with 0.10 m clearance on each side:")
for nm, ww, hh in (("plug flat", 1.2, 1.2), ("plug upright", 1.2, t_plug), ("yoke", M["yoke_w_m"], M["yoke_h_m"])):
    ok = ww + 2 * cl <= dw and hh + 2 * cl <= dh
    r.line(f"  {nm:<12} w {ww + 2 * cl:4.2f}/{dw}  h {hh + 2 * cl:5.3f}/{dh}  -> {ok}")
r.kv("door width margin for the plug", dw - (M["plug_w_m"] + 2 * cl), ".3f", "m")
c.publish(plug_mass_t=mass_t, plug_t_m=t_plug, corner_lmax_plug=lm, corridor_min=max(mins.values()),
          ladder_18_18=m.ladder_closed(1.8, 1.8))
r.save(c.out("l_corner"))
