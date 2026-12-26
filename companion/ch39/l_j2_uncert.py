"""Lesson j2: how uncertain is the chain?  Thyroid dose from I-131 (RC1
vented, class D) with lognormal teaching spreads on the release fraction,
pool DF, wind speed, dose coefficient and a multiplier on sigma_z, at two
distances.  The log-linear inputs have an exact answer; sigma_z does not."""
import math

import numpy as np

import chain as ch
import cloud
import common as c
from common import Report, m

u_ = c.reg("uncertainty.gsd")
N = int(u_["samples"])
net = ch.network()
i = net.index("I-131")
A1 = ch.activity(3600.0)[i]
share = c.reg("source_term.history")["element_share"]
fr = c.reg("source_term.release_fraction")["RC1"]["halogen"]
df = c.reg("source_term.pool_retention")["halogen"]
flt = c.reg("source_term.filter")["halogen"]
v = c.reg("source_term.confinement")["vent_rate_per_h"] / 3600.0
lam = net.lam[i]
th = c.reg("dose_model.thyroid")
tl = math.log(2.0) / lam / 86400.0
d0, _ = m.thyroid_dose_per_bq_intake(tl, float(net.e_lp[i]), float(net.e_em[i]), th)
breath = float(c.data.reg("ch35.intake")["breathing_m3_per_h"]) / 3600.0
base_Q = A1 * share * fr / df * v / (lam + v) * (1 - flt)
r = Report()
r.kv("samples N per distance", N, "d")
sig_exact = math.sqrt(sum(math.log(u_[k]) ** 2 for k in
                          ("release_fraction", "retention", "wind", "dose_coeff")))
res = {}
for x in (300.0, 1000.0):
    rng = np.random.default_rng(u_["seed"])
    sy, sz0 = (float(a) for a in ch.sigmas("D", x))
    chi0, u0, H = ch.chi_q_at("D", x, "vented")
    dose0 = base_Q * chi0 * math.exp(-lam * x / u0) * breath * d0
    f_f = m.lognormal(rng, 1.0, u_["release_fraction"], N)
    f_d = m.lognormal(rng, 1.0, u_["retention"], N)
    f_u = m.lognormal(rng, 1.0, u_["wind"], N)
    f_c = m.lognormal(rng, 1.0, u_["dose_coeff"], N)
    f_s = m.lognormal(rng, 1.0, u_["sigma_z"], N)
    ln = np.log(f_f / f_d / f_u * f_c)
    se_sig = ln.std(ddof=1) / math.sqrt(2 * (N - 1))
    sz = sz0 * f_s
    chi = (1.0 / (math.pi * (u0 * f_u) * sy * sz)) * np.exp(-0.5 * (H / sz) ** 2)
    dose = base_Q * f_f / f_d * chi * np.exp(-lam * x / (u0 * f_u)) * breath * d0 * f_c
    q = np.percentile(dose, [5, 50, 95])
    sz_only = (1.0 / (math.pi * u0 * sy * sz)) * np.exp(-0.5 * (H / sz) ** 2)
    res[x] = (dose0, ln.std(ddof=1), se_sig, q, np.log(dose).std(ddof=1),
              np.log(sz_only).std(ddof=1), sz0, H)
r.line()
r.line("Log-linear inputs only (f, DF, wind, coefficient): exact vs sampled")
r.kv("sigma of ln dose, exact", sig_exact, ".5f")
for x, t in res.items():
    r.kv(f"  sampled at {x:.0f} m (same seed)", t[1], ".5f")
r.kv("  standard error of a sampled sigma", res[300.0][2], ".5f")
r.kv("  (sampled - exact)/se", (res[300.0][1] - sig_exact) / res[300.0][2], ".2f")
r.line()
r.line("Full chain with the sigma_z multiplier (GSD %.1f)" % u_["sigma_z"])
rows = []
for x, t in res.items():
    q = t[3]
    rows.append([x, t[0], q[0], q[1], q[2], q[2] / q[0], t[5], t[4]])
r.table(["x m", "point Gy", "p5", "p50", "p95", "p95/p5", "s_ln(sz)", "s_ln all"], rows,
        ["g", ".2e", ".2e", ".2e", ".2e", ".3g", ".3f", ".3f"])
r.line("s_ln(sz): sigma of ln dose from the sigma_z multiplier alone")
r.line("H_eff = %.1f m; sigma_z(300 m) = %.1f m, sigma_z(1 km) = %.1f m"
       % (res[300.0][7], res[300.0][6], res[1000.0][6]))
r.line("single-input sigma ln: release %.3f, DF %.3f, wind %.3f, coeff %.3f"
       % tuple(math.log(u_[k]) for k in ("release_fraction", "retention", "wind", "dose_coeff")))
r.line()
r.line("Convergence estimate: %d independent streams of N = %d (seeds seed+1000+k)" % (8, N))
for x in (300.0, 1000.0):
    sy, sz0 = (float(a_) for a_ in ch.sigmas("D", x))
    chi0, u0, H = ch.chi_q_at("D", x, "vented")
    s_sz, lr, qs = [], [], []
    for k in range(8):
        rg = np.random.default_rng(int(u_["seed"]) + 1000 + k)
        f_f = m.lognormal(rg, 1.0, u_["release_fraction"], N)
        f_d = m.lognormal(rg, 1.0, u_["retention"], N)
        f_u = m.lognormal(rg, 1.0, u_["wind"], N)
        f_c = m.lognormal(rg, 1.0, u_["dose_coeff"], N)
        f_s = m.lognormal(rg, 1.0, u_["sigma_z"], N)
        szk = sz0 * f_s
        so = (1.0 / (math.pi * u0 * sy * szk)) * np.exp(-0.5 * (H / szk) ** 2)
        s_sz.append(np.log(so).std(ddof=1))
        dk = base_Q * f_f / f_d * (1.0 / (math.pi * (u0 * f_u) * sy * szk))             * np.exp(-0.5 * (H / szk) ** 2) * np.exp(-lam * x / (u0 * f_u)) * breath * d0 * f_c
        qk = np.percentile(dk, [5, 50, 95])
        lr.append(math.log(qk[2] / qk[0]))
        qs.append(np.log(qk))
    s_sz, lr = np.array(s_sz), np.array(lr)
    r.line("  x = %5.0f m: s_ln(sz) %.3f +- %.3f (sd over streams)"
           % (x, s_sz.mean(), s_sz.std(ddof=1)))
    r.line("            ln(p95/p5) %.2f +- %.2f" % (lr.mean(), lr.std(ddof=1)))
    sdq = np.array(qs).std(axis=0, ddof=1)
    r.line("            sd of ln(percentile): p5 %.3f, p50 %.3f, p95 %.3f"
           % tuple(sdq))
    r.line("            relative scatter, one stream: p5 %.1f %%, p50 %.1f %%, p95 %.1f %%"
           % tuple(100.0 * (np.exp(sdq) - 1.0)))
r.line()
r.line("the same sigma_z factor 1.5 up and down, 1 MeV cloud dose against ground chi/Q")
rows = []
for x in (300.0, 1000.0):
    _, u0, H = ch.chi_q_at("D", x, "vented")
    row = [x]
    for f in (1 / 1.5, 1.0, 1.5):
        def conc(dx, y, z, f=f):
            xx = x + dx
            on = xx > 1.0
            sy, sz = ch.sigmas("D", np.where(on, xx, 1.0))
            return np.where(on, m.plume(1.0, u0, y, z, H, sy, sz * f), 0.0)
        sy, sz = (float(a_) for a_ in ch.sigmas("D", x))
        row += [float(m.chi_q_ground(u0, H, sy, sz * f)), cloud.plume_kernel(conc, 1.0)]
    rows.append(row[:1] + [row[1] / row[3], row[5] / row[3], row[2] / row[4], row[6] / row[4]])
r.table(["x m", "chi/Q low", "chi/Q high", "cloud low", "cloud high"], rows, ["g", ".3f", ".3f", ".3f", ".3f"])
r.line()
r.line("the middle 90 percent as a multiple of the point value")
for x, t in res.items():
    r.line("  %5.0f m: %.4f to %.2f; I-131 effective, point %.3f uSv" % (x, t[3][0] / t[0], t[3][2] / t[0],
           base_Q * ch.chi_q_at("D", x, "vented")[0] * breath * 2.0e-8 * 1e6))
r.kv("four factors: mean / median = exp(s^2/2)", math.exp(sig_exact ** 2 / 2), ".2f")
s15 = math.sqrt(sig_exact ** 2 - math.log(3) ** 2 + math.log(1.5) ** 2)
r.kv("release fraction GSD 3 -> 1.5: s; factor", f"{s15:.3f}; {math.exp(s15):.2f}")
sd = math.sqrt(sig_exact ** 2 - math.log(2) ** 2)
r.kv("pool factor known exactly: factor", math.exp(sd), ".2f")
# leak path and cloud kerma, same spreads
rg = np.random.default_rng(int(u_["seed"]) + 7)
f_f, f_d, f_u, f_c, f_s = (m.lognormal(rg, 1.0, u_[k], N) for k in
                           ("release_fraction", "retention", "wind", "dose_coeff", "sigma_z"))
sy, sz = (float(a_) for a_ in ch.sigmas("D", 300.0))
g_ = c.reg("stack.geometry")
add = g_["wake_c"] * g_["building_height_m"] * g_["building_width_m"] / math.pi
lk = f_f / f_d / f_u * f_c * math.sqrt(sz ** 2 + add) / np.sqrt((sz * f_s) ** 2 + add)
r.line("leak path, 300 m, I-131, 5 and 95 percent: %.3f, %.1f of the point" % tuple(np.percentile(lk, [5, 95])))
lx = np.log(np.array([1 / 1.5, 1.0, 1.5]))
ly = np.log(np.array([rows[0][3], 1.0, rows[0][4]]))
cl = f_f / f_u * np.exp(np.polyval(np.polyfit(lx, ly, 2), np.clip(np.log(f_s), -0.9, 0.9)))
r.line("stack cloud kerma, 300 m (f, wind, sigma_z): %.3f, %.1f of the point" % tuple(np.percentile(cl, [5, 95])))
c.save(r, "l_j2_uncert")
