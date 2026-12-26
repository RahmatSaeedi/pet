"""Lesson c-char: characteristic values from a few tests (mean and fractile) and
the probability that a borehole grid misses a soft pocket."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

G = c.R("borehole_grid")
r = Report()
# ---- ten friction angles from a notional set of tests (generated, mean 33, sd 2.5)
rng = np.random.default_rng(473)
mu, sd = 33.0, 2.5
x = rng.normal(mu, sd, 10)
n = len(x)
r.line("ten phi' values (generated, true mean 33.0 deg, true sd 2.5 deg), seed 473")
r.line("  " + "  ".join(f"{v:.1f}" for v in x))
mean, s = float(x.mean()), float(x.std(ddof=1))
t = m.tcrit(n - 1, 0.95)
r.kv("sample mean", mean, ".3f", "deg")
r.kv("sample sd (n-1)", s, ".3f", "deg")
r.kv("t (0.95, 9)", t, ".4f")
r.kv("cautious mean  m - t s/sqrt(n)", m.char_mean(x), ".3f", "deg")
r.kv("cautious fractile  m - t s sqrt(1+1/n)", m.char_fractile(x), ".3f", "deg")
r.kv("naive fractile  m - 1.645 s", mean - 1.645 * s, ".3f", "deg")
r.line()
r.line("   n   t(0.95,n-1)   k_mean = t/sqrt(n)   k_frac = t sqrt(1+1/n)")
for nn in (3, 4, 6, 10, 20, 30, 100):
    tt = m.tcrit(nn - 1, 0.95)
    r.line(f"  {nn:3d}   {tt:9.4f}   {tt / math.sqrt(nn):14.4f}   {tt * math.sqrt(1 + 1 / nn):14.4f}")
# ---- Monte Carlo check of the two coverage statements
N = 200000
rg = np.random.default_rng(474)
X = rg.normal(mu, sd, (N, n))
mm = X.mean(1)
ss = X.std(1, ddof=1)
cm = mm - t * ss / math.sqrt(n)
cf = mm - t * ss * math.sqrt(1 + 1 / n)
p1 = float((cm <= mu).mean())
xnew = rg.normal(mu, sd, N)
p2 = float((xnew >= cf).mean())
r.line()
r.line(f"Monte Carlo, N = {N} samples of n = {n}")
r.kv("P(cautious mean <= true mean)", p1, ".4f")
r.kv("standard error", math.sqrt(p1 * (1 - p1) / N), ".4f")
r.kv("P(next test >= cautious fractile)", p2, ".4f")
r.kv("standard error", math.sqrt(p2 * (1 - p2) / N), ".4f")
p3 = float((xnew >= mm - 1.645 * ss).mean())
r.kv("same for the naive fractile", p3, ".4f")
# ---- borehole grid
s_, d_ = G["spacing_m"], G["lens_diameter_m"]
nx, ny = int(G["site_x_m"] // s_) + 1, int(G["site_y_m"] // s_) + 1
r.line()
r.line(f"grid spacing {s_:.0f} m on {G['site_x_m']:.0f} x {G['site_y_m']:.0f} m: {nx} x {ny} = {nx * ny} boreholes")
r.line("  d/s    P(hit) formula   MC       se(MC)")
rows = []
for ratio in (0.1, 0.2, 0.3, 0.5, 0.75, 1.0, 1.2, 1.4142):
    d = ratio * s_
    pf = m.p_hit_grid(d, s_)
    pm, se = m.p_hit_mc(d, s_, G["mc_n"], G["seed"])
    r.line(f"  {ratio:5.3f}  {pf:10.5f}   {pm:8.5f}  {se:7.5f}")
    rows.append((ratio, pf))
    if ratio == 0.3:
        hit03 = (pf, pm, se)
pl = m.p_hit_grid(d_, s_)
r.kv("lens 12 m on 40 m grid", pl, ".5f")
r.kv("expected pockets found if 5 pockets", 5 * pl, ".3f")
r.kv("spacing at which a 12 m lens is always hit", d_ / math.sqrt(2) * 1.0, ".3f", "m")
from scipy.optimize import brentq
sp90 = d_ * math.sqrt(math.pi / (4 * 0.9))          # small-lens formula, valid only for d <= s
s90 = brentq(lambda ss: m.p_hit_grid(d_, ss) - 0.9, 0.8 * d_, 3.0 * d_)
r.kv("spacing for P = 0.9 if the d <= s formula were used", sp90, ".3f", "m")
r.kv("P(hit) at that spacing (d > s, so the formula fails)", m.p_hit_grid(d_, sp90), ".4f")
r.kv("spacing for P = 0.9 by solving the exact P(d, s)", s90, ".3f", "m")
r.save(c.out("l_c_char"))
c.publish(char_mean_phi=m.char_mean(x), char_frac_phi=m.char_fractile(x), phi_sample_mean=mean, phi_sample_sd=s,
          mc_cm=p1, mc_cm_se=math.sqrt(p1 * (1 - p1) / N), mc_cf=p2, mc_cf_se=math.sqrt(p2 * (1 - p2) / N), mc_naive=p3,
          p_hit_lens=pl, n_boreholes=nx * ny, t95_9=t, hit03_f=hit03[0], hit03_mc=hit03[1], hit03_se=hit03[2], hit_n=G['mc_n'], mc_N=N, sp90=sp90, s90=s90, p_at_sp90=m.p_hit_grid(d_, sp90))
