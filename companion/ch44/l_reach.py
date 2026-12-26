"""Lesson d-reach: reach envelope as a circle from the shoulder; for which
statures is a point reachable; accommodation against panel height."""
import math

import common as c
import model as m
from homayoun.report import Report

A = c.R("anthropometry")
B = c.R("body_ratios")
mf, sf, mm, sm, sh = (A["stature_f_mean_mm"], A["stature_f_sd_mm"], A["stature_m_mean_mm"],
                      A["stature_m_sd_mm"], A["share_f"])
rr, ss = B["arm_reach_over_stature"], B["shoulder_height_over_stature"]
r = Report()
r.kv("A = r^2 - s^2 (per stature^2)", rr ** 2 - ss ** 2, ".4f")
r.line()
r.line("stature H    shoulder  reach(max)  shoulder-to-point dist at x=0.60")
for H in (1.452, 1.564, 1.697, 1.820):
    d = math.hypot(0.60, 1.2 - ss * H)
    r.line(f"{H:5.3f} m    {ss * H:5.3f}   {rr * H:6.3f} m   z=1.20 m: {d:5.3f}  ok={d <= rr * H}")
r.line()
x = 0.60
r.line(f"panel point at horizontal distance x = {x} m; reachable statures:")
r.line("z m    H_low   H_high   accommodated (mixed)")
best = (0, 0)
rows = []
for z in [0.6 + 0.05 * k for k in range(0, 29)]:
    iv = m.reach_interval(x, z, rr, ss)
    if iv is None:
        continue
    lo, hi, Aq = iv
    # (A) H^2 + B H + C >= 0 ; here A<0 so feasible between roots
    f = m.mix_cdf(hi * 1000, mf, sf, mm, sm, sh) - m.mix_cdf(lo * 1000, mf, sf, mm, sm, sh) if Aq < 0 else float("nan")
    rows.append((z, lo, hi, f))
    if f > best[1]:
        best = (z, f)
for z, lo, hi, f in rows:
    if abs(z * 100 % 10) < 1e-6 or abs(z * 100 % 10 - 10) < 1e-6:
        r.line(f"{z:4.2f}  {lo:6.3f}  {hi:6.3f}   {f:6.4f}")
r.line()
r.kv("best panel height (grid)", best[0], ".2f", "m")
r.kv("accommodation there", best[1], ".4f")
# explicit single-sex checks at the best height
iv = m.reach_interval(x, best[0], rr, ss)
r.kv("women accommodated there", m.Phi((iv[1] * 1000 - mf) / sf) - m.Phi((iv[0] * 1000 - mf) / sf), ".4f")
r.kv("men accommodated there", m.Phi((iv[1] * 1000 - mm) / sm) - m.Phi((iv[0] * 1000 - mm) / sm), ".4f")
# how the answer moves with panel depth
r.line()
r.line("accommodation at the best height for other panel depths x:")
for xx in (0.30, 0.45, 0.60, 0.70):
    bz, bf = 0, 0
    for k in range(0, 281):
        z = 0.6 + 0.005 * k
        iv = m.reach_interval(xx, z, rr, ss)
        if iv is None or iv[2] >= 0:
            continue
        f = m.mix_cdf(iv[1] * 1000, mf, sf, mm, sm, sh) - m.mix_cdf(iv[0] * 1000, mf, sf, mm, sm, sh)
        if f > bf:
            bz, bf = z, f
    r.line(f"  x={xx:4.2f} m: best z = {bz:5.3f} m, accommodated {bf:.4f}")
# brute-force check of one interval edge
iv = m.reach_interval(0.60, 1.20, rr, ss)
H1, H2 = iv[0], iv[1]
r.line()
r.kv("x=0.60 z=1.20 roots", f"{H1:.4f} {H2:.4f}")
r.kv("reach_ok just inside both", m.reach_ok(H1 + 1e-4, 0.60, 1.2, rr, ss) and m.reach_ok(H2 - 1e-4, 0.60, 1.2, rr, ss))
r.kv("reach_ok just outside both", m.reach_ok(H1 - 1e-4, 0.60, 1.2, rr, ss) or m.reach_ok(H2 + 1e-4, 0.60, 1.2, rr, ss))
c.publish(reach_best_z=best[0], reach_best_acc=best[1])
r.save(c.out("l_reach"))
