"""Lesson e-access: accessibility as measurable criteria: ramp force, door
width against a distribution, gurney geometry."""
import math

import common as c
import model as m
from homayoun.report import Report

A = c.R("access")
mass, mu_r, F, rise = A["mass_kg"], A["roll_mu"], A["push_force_N"], A["ramp_rise_m"]
r = Report()
r.line("ramp 1:n, mass 100 kg, rolling coefficient 0.02:")
r.line("   n    theta deg   F N    F/(m g)   length for 0.75 m rise   work J")
for n in (6, 8, 12, 15, 20, 24):
    f, th = m.ramp_force(mass, mu_r, n)
    Lr = rise / math.sin(th)
    r.line(f"{n:4d}  {math.degrees(th):7.3f}  {f:7.2f}  {f / (mass * 9.81):7.4f}  {Lr:10.2f} m {f * Lr:12.1f}")
n_max = m.ramp_ratio_for_force(mass, mu_r, F)
r.kv("slope 1:n that a 60 N push can sustain", n_max, ".2f")
r.kv("for 90 N", m.ramp_ratio_for_force(mass, mu_r, 90.0), ".2f")
r.kv("for 40 N", m.ramp_ratio_for_force(mass, mu_r, 40.0), ".2f")
f12, th12 = m.ramp_force(mass, mu_r, A["ramp_ratio"])
r.kv("1:12 force", f12, ".2f", "N")
r.kv("1:12 force / 60 N", f12 / F, ".3f")
r.kv("energy to lift 100 kg by the rise, m g h", mass * 9.81 * rise, ".1f", "J")
r.line()
mw, sw, hand = A["chair_width_mean_m"], A["chair_width_sd_m"], A["hand_allow_m"]
r.line("clear door width needed = chair width + hand allowance 0.10 m")
r.line("clear width m   fraction of chairs passing")
for wd in A["door_widths_m"]:
    need = wd - hand
    r.line(f"   {wd:4.2f}        {m.Phi((need - mw) / sw):.6f}")
r.kv("width for 99.9 % of chairs", mw + hand + m.ND.inv_cdf(0.999) * sw, ".4f", "m")
r.kv("width for 99.99 % of chairs", mw + hand + m.ND.inv_cdf(0.9999) * sw, ".4f", "m")
r.line()
gl, gw = A["gurney_len_m"], A["gurney_wid_m"]
r.line("gurney 2.05 x 0.70 m around a right-angle corner (equal corridors a):")
r.line("   a m   L_max(w=0)   L_max(w=0.70)   passes?")
for a in (1.2, 1.5, 1.8, 2.1, 2.4):
    l0 = m.ladder_closed(a, a)
    lw, th = m.corner_lmax(a, a, gw)
    r.line(f"  {a:4.2f}   {l0:8.3f}     {lw:8.3f}      {'yes' if lw >= gl else 'no'}")
# smallest corridor for the gurney, by bisection
lo, hi = 0.8, 3.0
for _ in range(60):
    mid = 0.5 * (lo + hi)
    if m.corner_lmax(mid, mid, gw, n=4001)[0] >= gl:
        hi = mid
    else:
        lo = mid
r.kv("narrowest equal corridor for the gurney", hi, ".3f", "m")
c.publish(access_ramp_n=n_max, access_f12=f12, access_corridor=hi)
r.save(c.out("l_access"))
