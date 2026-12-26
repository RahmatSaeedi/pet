"""Lesson d-anthro: stature distributions, percentiles, accommodation."""
import math

import common as c
import model as m
from homayoun.report import Report

A = c.R("anthropometry")
mf, sf, mm, sm, sh = (A["stature_f_mean_mm"], A["stature_f_sd_mm"], A["stature_m_mean_mm"],
                      A["stature_m_sd_mm"], A["share_f"])
r = Report()
z5, z95 = -1.6448536269514722, 1.6448536269514722
r.table(["group", "mean", "sd", "P5", "P95", "P95-P5"],
        [["women", mf, sf, mf + z5 * sf, mf + z95 * sf, 2 * z95 * sf],
         ["men", mm, sm, mm + z5 * sm, mm + z95 * sm, 2 * z95 * sm]],
        ["s", ".0f", ".0f", ".1f", ".1f", ".1f"])
r.line()
p5 = m.mix_ppf(0.05, mf, sf, mm, sm, sh)
p50 = m.mix_ppf(0.50, mf, sf, mm, sm, sh)
p95 = m.mix_ppf(0.95, mf, sf, mm, sm, sh)
r.kv("mixed 50/50: P5", p5, ".1f", "mm")
r.kv("mixed 50/50: P50", p50, ".1f", "mm")
r.kv("mixed 50/50: P95", p95, ".1f", "mm")
r.kv("mean of the mixture", sh * mf + (1 - sh) * mm, ".1f", "mm")
var = sh * (sf ** 2 + mf ** 2) + (1 - sh) * (sm ** 2 + mm ** 2) - (sh * mf + (1 - sh) * mm) ** 2
r.kv("sd of the mixture", math.sqrt(var), ".2f", "mm")
r.line()
r.line("a limit set at the MEAN of the mixture, 'bigger is worse' dimension:")
lim = sh * mf + (1 - sh) * mm
r.kv("fraction accommodated (stature below limit)", m.mix_cdf(lim, mf, sf, mm, sm, sh), ".4f")
r.line("a limit set at P95 of men:")
lm = mm + z95 * sm
r.kv("women accommodated", m.Phi((lm - mf) / sf), ".4f")
r.kv("men accommodated", m.Phi((lm - mm) / sm), ".4f")
r.kv("mixed accommodated", m.mix_cdf(lm, mf, sf, mm, sm, sh), ".4f")
r.line("a limit set at P5 of women, 'smaller is worse' (shortest-user dimension):")
lw = mf + z5 * sf
r.kv("women accommodated", 1 - m.Phi((lw - mf) / sf), ".4f")
r.kv("mixed accommodated", 1 - m.mix_cdf(lw, mf, sf, mm, sm, sh), ".4f")
r.line("adjustable range from P5 women to P95 men (both ends):")
r.kv("mixed accommodated", m.mix_cdf(lm, mf, sf, mm, sm, sh) - m.mix_cdf(lw, mf, sf, mm, sm, sh), ".4f")
r.kv("range width", lm - lw, ".1f", "mm")
r.line()
r.line("z needed for a target accommodation (one-sided, normal):")
for p in (0.90, 0.95, 0.975, 0.99):
    r.line(f"  {p:5.3f}: z = {m.ND.inv_cdf(p):.4f}")
r.line("fraction within +-k sd of the mean:")
for k in (0.5, 1, 1.645, 2, 3):
    r.line(f"  k={k:5.3f}: {m.Phi(k) - m.Phi(-k):.4f}")
r.line()
# mean-design: a pass/fail with limit at group mean: women half, men nearly all
r.kv("design for the mean of the mixture, 'smaller is worse': mixed",
     1 - m.mix_cdf(lim, mf, sf, mm, sm, sh), ".4f")
c.publish(anthro_p5_mix=p5, anthro_p95_mix=p95, anthro_mean_mix=lim,
          anthro_acc_menp95_mixed=m.mix_cdf(lm, mf, sf, mm, sm, sh),
          anthro_acc_range=m.mix_cdf(lm, mf, sf, mm, sm, sh) - m.mix_cdf(lw, mf, sf, mm, sm, sh))
r.save(c.out("l_anthro"))
