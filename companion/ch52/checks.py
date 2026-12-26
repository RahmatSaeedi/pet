"""Chapter 52 validation rows: each check computes TWO routes and records what
differs between them and which kind of relation they have (D-928, D-935a).
No row is graded independent unless neither route is derivable from the other
by dropping terms; this chapter's inputs are all teaching values (c), so most
rows are same-model or consistency checks and are labelled so.
Writes expected/valid.json and expected/checks.txt.  Raw strings only."""
import itertools
import json
import math

import numpy as np

import common as c
import model as m
from homayoun.report import Report

OUT = {}


def add(key, name_fa, a, b, cat, what_fa, se=None, n=None):
    rel = None if (b == 0) else (a - b) / b
    OUT[key] = {"name_fa": name_fa, "route_a": a, "route_b": b, "rel_diff": rel,
                "cat": cat, "what_fa": what_fa}
    if se is not None:
        OUT[key]["se_abs"] = se
        OUT[key]["n"] = n
        OUT[key]["sigma"] = (a - b) / se if se else None


g, t = c.GRID, c.TR
u_r, u_x = m.tr_r_x(t["u_k"], t["P_k_kW"], t["S_kVA"])

# 1. rms by the midpoint rule against Vm / sqrt 2
Vm = 230.0 * math.sqrt(2)
w = 2 * math.pi * g["f_Hz"]
add("rms", "مقدار مؤثر موج سینوسی", m.rms_numeric(lambda x: Vm * np.sin(w * x), 1.0 / g["f_Hz"]), Vm / math.sqrt(2),
    "numeric", "قاعده نقطه میانی روی ۲۰۰۰۰ نقطه در برابر فرمول بسته؛ همان تعریف")

# 2. three-phase instantaneous power: sampled sum against 1.5 Vm Im cos(phi)
phi = math.radians(30.0)
_, pa, pb, pc, ps_ = m.three_phase_power_samples(1.0, 1.0, phi, 12)
add("three_phase", "توان لحظه‌ای سه‌فاز (مجموع سه فاز)", float(ps_.mean()), 1.5 * math.cos(phi),
    "numeric", "میانگین دوازده نمونه مجموع در برابر فرمول بسته ۱٫۵ ضرب کسینوس؛ در نمونه‌ها نوسانی دیده نمی‌شود")

# 3. regulation: approximate against exact
ap = m.tr_regulation(u_r, u_x, 1.0, 0.8)
ex = m.tr_regulation_exact(u_r, u_x, 1.0, 0.8)
add("regulation", "افت ولتاژ ترانسفورماتور در بار کامل و ضریب توان ۰٫۸", ap, ex, "approx",
    "فرمول خطی (جمع مؤلفه‌ها) در برابر اندازه دقیق تفاضل مختلط؛ فرمول خطی از دقیق با حذف جمله درجه دوم می‌آید")

# 4. peak factor kappa against the numeric first peak
z = m.sc_impedance_pu(1e6, g["S_sc_mv_MVA"] * 1e6, g["X_over_R_mv"], t["S_kVA"] * 1e3, t["u_k"], u_r)
Zb = 400.0 ** 2 / 1e6
R, X = z.real * Zb, z.imag * Zb
L = X / w
Vm_ph = math.sqrt(2) * 400.0 / math.sqrt(3)
_, ii = m.sc_transient_numeric(Vm_ph, R, L, g["f_Hz"], math.atan2(X, R) - math.pi / 2, 0.04, 8001)
add("kappa", "ضریب اوج جریان اتصال کوتاه", m.peak_factor(R / X), float(max(abs(ii)) / (Vm_ph / math.hypot(R, X))),
    "approx", "فرمول نیم‌چرخه ۱ به‌علاوه نمایی در برابر اوج واقعی انتگرال‌گیری عددی؛ فرمول، جریان را در نیم‌دور حساب می‌کند، ولی اوج واقعی کمی زودتر است")

# 5. six-pulse fundamental, numeric Fourier against the closed form
amps = m.fourier_coeffs(lambda th: m.six_pulse_current(th, 1.0), 49)
add("fund6", "دامنه مؤلفه اصلی جریان شش‌پالسی", amps[1], 2 * math.sqrt(3) / math.pi, "numeric",
    "ضریب فوریه با ۲۰۰۰۰ نقطه در برابر فرمول بسته دو رادیکال سه بر پی")

# 6. THD of the six-pulse spectrum, to h = 49, against the infinite-series limit
add("thd6", "اعوجاج هارمونیک کل شش‌پالسی", m.thd(amps), math.sqrt(math.pi ** 2 / 9 - 1), "trunc",
    "مجموع تا مرتبه ۴۹ در برابر مجموع بی‌نهایت جمله؛ تفاوت همان جمله‌های حذف‌شده است")

# 7. Peukert round trip
I = 40.0
Cn = m.peukert_capacity_Ah(I, 2.0, 10.0, 1.2)
add("peukert", "رفت و برگشت قانون پوکرت (ظرفیت و زمان)", m.peukert_time_h(Cn, I, 10.0, 1.2), 2.0, "cons",
    "زمان از ظرفیتی که خودش از همان زمان ساخته شد")

# 8. RBD reduction against the 32-state enumeration
ie, rec, ps, rel = c.IE, c.REC, c.PSA, c.REL
q_grid = ie["loop_per_a"] * rec["offsite_tau_h"] / 8760.0
q_fp = m.beta_parallel_2(q_grid, c.BETA5)
q_tp = m.beta_parallel_2(rel["tr_q"], c.BETA5)
q_bus = ps["bus_per_h"] * c.TESTING["mttr_h"]
q_dg1 = ps["edg_fts"] + ps["edg_ftr_per_h"] * c.TESTING["mission_h"]
q_dgp = m.beta_parallel_2(q_dg1, c.BETA5)
q_ats = rel["ats_fts"]
q_util = 1 - (1 - q_fp) * (1 - q_tp)
q_dgpath = 1 - (1 - q_dgp) * (1 - q_ats)
q_sys = 1 - (1 - q_util * q_dgpath) * (1 - q_bus)
blocks = {"feed": q_fp, "tr": q_tp, "bus": q_bus, "dg": q_dgp, "ats": q_ats}
names = list(blocks)
tot = 0.0
for st in itertools.product([0, 1], repeat=5):
    p = 1.0
    for nm, s in zip(names, st):
        p *= blocks[nm] if s else 1 - blocks[nm]
    f = dict(zip(names, st))
    if f["bus"] or not ((not (f["feed"] or f["tr"])) or (not (f["dg"] or f["ats"]))):
        tot += p
add("rbd", "عدم دسترس‌پذیری تأمین: ساده‌کردن بلوکی در برابر شمارش ۳۲ حالت", q_sys, tot, "cons",
    "هر دو از همان پنج بلوک ساخته می‌شوند؛ شمارش فقط ضرب‌ها را بدون ساده‌سازی جبری جمع می‌کند")

# 9-11. blackout probability: closed form, Markov, Monte Carlo
q, lam = ps["edg_fts"], ps["edg_ftr_per_h"]
tau, T = rec["offsite_tau_h"], c.TESTING["mission_h"]
Pc = m.blackout_prob_given_loop(q, lam, T, tau)
Pm = m.blackout_markov(q, lam, 1.0 / tau, T)
add("closed_markov", "احتمال بی‌برقی کامل در ساعت ۲۴: فرمول بسته در برابر زنجیره مارکوف", Pc, Pm, "cons",
    "جواب معادله‌های زنجیره همان فرمول بسته است؛ دو راه مستقل نیستند")
rng = np.random.default_rng(5252)
n = 2_000_000
gb = rng.exponential(tau, n)
dgf = rng.random(n) < q
rf = rng.exponential(1.0 / lam, n)
Pmc = float(((gb > T) & (dgf | (rf < T))).mean())
se = math.sqrt(Pmc * (1 - Pmc) / n)
add("mc", "احتمال بی‌برقی کامل در ساعت ۲۴: مونت‌کارلو در برابر فرمول بسته", Pmc, Pc, "numeric",
    "نمونه‌گیری از همان توزیع‌ها در برابر حل دقیق همان‌ها",
    se=se, n=n)

# 12. optimal test interval against Chapter 38
lam_sb, t_d = ps["sensor_per_h"], c.TESTING["test_downtime_h"]
add("test_interval", "فاصله بهینه آزمون: این فصل در برابر فصل ۳۸", math.sqrt(2 * t_d / lam_sb),
    c.read_key(38, "standby.test_interval_opt_h"), "rerun",
    "همان فرمول با همان ورودی‌های فصل ۳۸؛ اجرای دوباره")

# 13. campus fault level: scalar against vector impedance sum
zs = 1e6 / (g["S_sc_mv_MVA"] * 1e6)
zt = t["u_k"] * 1e6 / (t["S_kVA"] * 1e3)
ang = math.atan(g["X_over_R_mv"])
import cmath
z1 = m.sc_impedance_pu(1e6, g["S_sc_mv_MVA"] * 1e6, g["X_over_R_mv"], t["S_kVA"] * 1e3, t["u_k"], u_r)
zsv = zs * cmath.exp(1j * ang)
zcl = zsv + (z1 - zsv) / 2
vec = abs(zcl) and (abs(z1) / abs(zcl))
sca = (zs + zt) / (zs + zt / 2)
add("campus_ratio", "نسبت جریان اتصال کوتاه با کلید پیوند بسته به جریان با کلید باز", sca, vec, "approx",
    "جمع اسکالر اندازه‌ها در برابر جمع برداری مختلط؛ اسکالر زاویه‌های شبکه و ترانسفورماتور را یکی می‌گیرد")

# 14. WE 52-3: Markov steady state against the RBD-style product
Wd = c.R("we_inputs")["we3"]
lam_g = ie["loop_per_a"] / Wd["T_year_h"]
mu_g = 1.0 / rec["offsite_tau_h"]
mu_d = 1.0 / c.TESTING["mttr_h"]
lam_sb_w = Wd["lam_sb_per_h"]
Q = np.zeros((4, 4))
Q[0, 1] = lam_g * (1 - q); Q[0, 2] = lam_g * q; Q[0, 3] = lam_sb_w
Q[1, 0] = mu_g; Q[1, 2] = lam
Q[2, 0] = mu_g
Q[3, 0] = mu_d; Q[3, 2] = lam_g
for k in range(4):
    Q[k, k] = -Q[k].sum()
pst = m.markov_steady_state(Q)
prod = (lam_g / mu_g) * ((q + lam / mu_g) + lam_sb_w / mu_d)
add("we3", "مثال ۳: چهار حالت مارکوف در برابر حاصل‌ضرب بلوکی", float(pst[2]), prod, "approx",
    "حل دقیق دستگاه خطی در برابر ضرب عدم دسترس‌پذیری دو منبع؛ حاصل‌ضرب وابستگی دو منبع را حذف می‌کند")

# 15. one load step: energy balance without engine help against dE/dt integrated in small steps
import night as nt
Pst = nt.groups()["fan_exhaust"][0]
fa = 50.0 * math.sqrt(1 - Pst * 0.3 / nt.E0)
add("step", "بسامد دیزل ۰٫۳ ثانیه پس از پله بادزن، بدون توان موتور دیزل", fa,
    50.0 + m.freq_rate(Pst / nt.S_G, c.DSL["H_s"]) * 0.3, "approx",
    "ترازنامه انرژی در برابر خط مماس با شیب آغازی؛ خط مماس خمیدگی جذر را حذف می‌کند")
# 16. stepped loading, time step halved
s1 = nt.simulate(nt.in_steps(), t_end=60.0)
s2 = nt.simulate(nt.in_steps(), t_end=60.0, dt=0.001)
add("dt", "کمترین بسامد با وصل نوبتی، گام زمانی ۲ و ۱ میلی‌ثانیه", float(s1[:, 1].min()), float(s2[:, 1].min()), "numeric",
    "همان معادله با گام نصف؛ فقط خطای گام زمانی را نشان می‌دهد")

with open(c.out("valid").replace(".txt", ".json"), "w", encoding="utf-8", newline="\n") as fh:
    json.dump(OUT, fh, ensure_ascii=False, indent=1)
r = Report()
for k, v in OUT.items():
    d = "n/a" if v["rel_diff"] is None else f"{v['rel_diff']:+.2e}"
    r.line(f"{k:14s} {v['cat']:8s} {v['route_a']:<14.6g} {v['route_b']:<14.6g} {d}")
r.save(c.out("checks"))
print(r.text())
