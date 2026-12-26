"""Lesson c-tests: a synthetic direct-shear series, the least-squares envelope and
what its scatter does to c and phi (replicates with known truth)."""
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

S = c.R("shear_series")
sig = np.array(S["sigma_kPa"], float)
tphi = math.tan(math.radians(S["phi_true_deg"]))
rng = np.random.default_rng(S["seed"])
tau = S["c_true_kPa"] + sig * tphi + rng.normal(0.0, S["noise_sd_kPa"], len(sig))
f = m.fit_line(sig, tau)
t95 = m.tcrit(f["n"] - 2, 0.975)
phi_hat = math.degrees(math.atan(f["b"]))
r = Report()
r.line("synthetic series: tau = c + sigma tan(phi) + noise (seed %d, n = %d)" % (S["seed"], f["n"]))
r.table(["sigma kPa", "tau kPa"], [[a, b] for a, b in zip(sig, tau)], [".0f", ".2f"])
r.line()
r.kv("fitted slope b = tan(phi)", f["b"], ".5f")
r.kv("fitted intercept a = c", f["a"], ".3f", "kPa")
r.kv("residual sd s (n-2 dof)", f["s"], ".3f", "kPa")
r.kv("standard error of b", f["se_b"], ".5f")
r.kv("standard error of a", f["se_a"], ".3f", "kPa")
r.kv("t (0.975, n-2)", t95, ".4f")
r.kv("phi_hat", phi_hat, ".3f", "deg")
lo = math.degrees(math.atan(f["b"] - t95 * f["se_b"]))
hi = math.degrees(math.atan(f["b"] + t95 * f["se_b"]))
r.kv("95 % interval for phi", 0.0, ".0f").lines[-1] = f"95 % interval for phi ......... {lo:.3f} to {hi:.3f} deg"
r.kv("95 % interval for c", 0.0, ".0f").lines[-1] = f"95 % interval for c ........... {f['a'] - t95 * f['se_a']:.2f} to {f['a'] + t95 * f['se_a']:.2f} kPa"
# line forced through the origin
b0 = float((sig * tau).sum() / (sig * sig).sum())
r.kv("through-origin slope", b0, ".5f")
r.kv("phi through origin", math.degrees(math.atan(b0)), ".3f", "deg")
# replicates with known truth
n = S["mc_n"]
rg = np.random.default_rng(S["seed"] + 1)
Y = S["c_true_kPa"] + sig * tphi + rg.normal(0.0, S["noise_sd_kPa"], (n, len(sig)))
xm = sig.mean()
sxx = ((sig - xm) ** 2).sum()
B = ((sig - xm) * (Y - Y.mean(1, keepdims=True))).sum(1) / sxx
A = Y.mean(1) - B * xm
res = Y - (A[:, None] + B[:, None] * sig)
s_ = np.sqrt((res ** 2).sum(1) / (len(sig) - 2))
seb = s_ / math.sqrt(sxx)
cover = float((np.abs(B - tphi) <= t95 * seb).mean())
se_cov = math.sqrt(cover * (1 - cover) / n)
r.line()
r.line(f"replicates n = {n}: coverage of the 95 % interval for tan(phi)")
r.kv("coverage", cover, ".4f")
r.kv("standard error of the coverage", se_cov, ".4f")
corr = float(np.corrcoef(A, B)[0, 1])
th_corr = -xm / math.sqrt(sxx / len(sig) + xm * xm)
r.kv("correlation of a and b (replicates)", corr, ".4f")
r.kv("correlation from theory -xm/sqrt(sxx/n+xm^2)", th_corr, ".4f")
r.kv("mean of phi_hat over replicates", float(np.degrees(np.arctan(B)).mean()), ".3f", "deg")
r.kv("sd of phi_hat over replicates", float(np.degrees(np.arctan(B)).std(ddof=1)), ".3f", "deg")
r.kv("sd of c_hat over replicates", float(A.std(ddof=1)), ".3f", "kPa")
r.save(c.out("l_c_tests"))
c.publish(phi_hat=phi_hat, c_hat=f["a"], se_b=f["se_b"], se_a=f["se_a"], cover=cover, cover_se=se_cov,
          corr_ab=corr, corr_ab_theory=th_corr, phi_lo=lo, phi_hi=hi, t95_dof6=t95, tan_phi_hat=f["b"], s_res=f["s"],
          sxx=sxx, sig_mean=xm)
