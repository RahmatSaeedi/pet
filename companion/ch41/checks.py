"""Validation rows of Chapter 41 (each says what DIFFERS between the two routes, D-928).
Writes expected/checks.json and checks.txt. Run after the lesson programs."""
import json
import math
import random
import common as c
from common import Report, ROOT, m, data
import l_c_inputs
import l_d_seismic  # noqa: F401
import l_d_class as lc
import l_f_interfaces  # noqa: F401
import we1_decomp as w1
import we2_classify  # noqa: F401


def reach(n, edges):
    r = [[i == j for j in range(n)] for i in range(n)]
    for a, b in edges:
        r[a][b] = True
    for k in range(n):
        for i in range(n):
            if r[i][k]:
                for j in range(n):
                    if r[k][j]:
                        r[i][j] = True
    return r


def rows():
    out = []
    # 1. seismic closed form against numerical integration of the hazard
    v = c.reg("seismic")
    ad = m.level_for(v["design_exceedance_per_a"], v["H0_per_a"], v["a0_g"], v["slope_p"])
    a = m.pf_closed(2 * ad, 0.4, v["H0_per_a"], v["a0_g"], v["slope_p"])
    b = m.pf_numeric(2 * ad, 0.4, v["H0_per_a"], v["a0_g"], v["slope_p"])
    out.append(dict(key="seismic_pf", fa="شکست لرزه‌ای: فرمول بسته $H(A_m)e^{p^2\\beta^2/2}$ در برابر انتگرال عددی", rel=(a - b) / b,
                    se=None, n=None, ind="same_exact_numeric",
                    diff="فرمول بسته از ویژگی نمایی لگ‌نرمال می‌آید و انتگرال عددی هرگز آن را به کار نمی‌برد؛ ولی هر دو همان منحنی خطر و همان شکنندگی را فرض کرده‌اند"))
    # 2. margin stack: closed form against Monte Carlo (same model)
    mv = c.reg("margin_stack")
    cf = m.stack_corr(mv["n_factors"], mv["sigma_each"], 0.5)
    q, se, ns = m.stack_mc(mv["n_factors"], mv["sigma_each"], 0.5, mv["mc_samples"], mv["mc_seed"] + 50, mv["quantile"])
    out.append(dict(key="margin_mc", fa="مقدار ۹۵٪ انباشت حاشیه در $\\rho=0.5$: فرمول بسته در برابر مونت‌کارلو", rel=(q - cf) / cf,
                    se=se / cf, n=ns, seed=mv["mc_seed"] + 50, ind="same_exact_numeric",
                    diff="نمونه‌گیری در برابر فرمول؛ هر دو همبستگی $\\rho=0.5$ و لگ‌نرمال‌بودن را فرض کرده‌اند، پس توافق درباره آن فرض‌ها هیچ نمی‌گوید"))
    # 3. log sensitivity: finite difference against the power-law exponents
    br, pool = data.reg("ch37.breach"), data.reg("ch22.pool")
    x = [pool["surface_m2"], pool["depth_m"], br["diameter_m"], br["Cd"], br["core_top_m"]]
    f = lambda A, H, d, cd, h: m.drain_time_s(A, cd, d, H, h)
    s_fd = m.log_sens(f, x, 2)
    out.append(dict(key="sens_d", fa="حساسیت زمان تخلیه به قطر روزنه: تفاضل مرکزی در برابر توان تحلیلی $-2$", rel=(s_fd - (-2.0)) / 2.0,
                    se=None, n=None, ind="same_exact_numeric",
                    diff="تفاضل عددی روی تابع کامل در برابر نمای توانی از ساختار فرمول؛ همان فرمول"))
    # 4. drain time against Chapter 37's published value
    t = f(*x) / 3600.0
    t37 = c.hv(37, "loca.drain_time_to_core_top_h")
    out.append(dict(key="drain_ch37", fa="زمان تخلیه: این فصل در برابر مقدار منتشرشده فصل ۳۷", rel=(t - t37) / t37, se=None, n=None, ind="rerun",
                    diff="همان فرمول تورچلی و همان ورودی‌ها؛ فقط بازتولید است و چیزی را مستقل نمی‌سنجد"))
    # 5. capture-recapture: Lincoln-Petersen on simulated counts against the true count.
    # NOTE (D-938): this is a SECOND sample of the same estimator the cv=0 row of
    # l_f_capture.py draws (that one seeds 4102). The seed is published in the row so
    # the two can be reconciled instead of read as a contradiction.
    cap_seed = 4103
    rng = random.Random(cap_seed)
    cv = c.reg("capture")
    est = []
    for _ in range(cv["trials"]):
        n1, n2, k = m.capture_trial(cv["N_true"], cv["e1"], cv["e2"], 0.0, rng)
        est.append(m.chapman(n1, n2, k))
    mean = sum(est) / len(est)
    sd = (sum((e - mean) ** 2 for e in est) / (len(est) - 1)) ** 0.5
    out.append(dict(key="capture", fa="برآورد چپمن با بازبین‌های هم‌ارز در برابر شمار واقعی ۱۰۰", rel=(mean - cv["N_true"]) / cv["N_true"],
                    se=sd / len(est) ** 0.5 / cv["N_true"], n=len(est), seed=cap_seed, ind="independent",
                    diff="شمار واقعی را خود شبیه‌سازی می‌سازد و برآوردگر آن را نمی‌بیند؛ مسیر دوم داده را از مسیر اول مستقل می‌گیرد"))
    # 6. SCC (Kosaraju) against mutual reachability by Warshall closure
    iv = c.reg("interfaces")
    e = [tuple(z) for z in iv["edges"]]
    n = len(iv["systems_en"])
    r = reach(n, e)
    blocks = {frozenset(j for j in range(n) if r[i][j] and r[j][i]) for i in range(n)}
    a1 = sorted(sorted(g) for g in m.scc(n, e))
    a2 = sorted(sorted(g) for g in blocks)
    out.append(dict(key="scc", fa="بلوک‌های همبند قوی ماتریس $N^2$: الگوریتم کوزاراجو در برابر بستار تعدی وارشال", rel=0.0 if a1 == a2 else 1.0,
                    se=None, n=None, ind="independent",
                    diff="دو الگوریتم متفاوت برای یک تعریف روی یک گراف؛ آن‌ها گراف را نمی‌سنجند، فقط کد را"))
    # 7. WE 41-1: sum over injections, loop against geometric closed form
    lam, sc, slot, ff, nb, per_day, per_batch = w1.chain()
    nn = int(math.ceil(per_batch))
    loop = sum(ff["admin_activity_MBq"] * math.exp(lam * (k // sc) * slot) for k in range(nn))
    q = math.exp(lam * slot)
    closed = ff["admin_activity_MBq"] * (sc * (q ** (nn // sc) - 1) / (q - 1) + (nn % sc) * q ** (nn // sc))
    out.append(dict(key="we1_sum", fa="فعالیت لازم هنگام تزریق: حلقه تزریق‌ها در برابر مجموع هندسی", rel=(loop - closed) / closed, se=None, n=None,
                    ind="same_exact_numeric", diff="جمع صریح در برابر فرمول بسته مجموع هندسی؛ همان مدل و همان ورودی‌ها"))
    # 8. classification: E of s4 recomputed by hand from published keys
    F, D, Fcf, rws = lc.ssc_rows()
    cat = data.reg("ch37.pie_catalogue")
    f_hr = sum(z["f"] for z in cat if "HR" in z["fn"].split(","))
    e4 = f_hr * c.hv(39, "dose.RC1.vented.thyroid_inhalation.300m")
    e4p = [z for z in rws if z[0] == "s4"][0][6]
    out.append(dict(key="class_s4", fa="شاخص $E$ سازه s4: برنامه در برابر محاسبه دوباره از کلیدهای منتشرشده", rel=(e4p - e4) / e4, se=None, n=None,
                    ind="rerun", diff="همان داده و همان فرمول با کدی جدا؛ بازتولید است"))
    # 9. capture-recapture with heterogeneous difficulty: simulated mean of m against the exact expectation
    het_seed = 4104
    rng2 = random.Random(het_seed)
    cvh = 1.0
    ms = []
    for _ in range(cv["trials"]):
        ms.append(m.capture_trial(cv["N_true"], cv["e1"], cv["e2"], cvh, rng2)[2])
    mm = sum(ms) / len(ms)
    sdm = (sum((x - mm) ** 2 for x in ms) / (len(ms) - 1)) ** 0.5
    e1, e2 = cv["e1"], cv["e2"]
    nq = 120000
    hq = 60.0 / nq
    fq = lambda d: min(1.0, e1 * d) * min(1.0, e2 * d) * math.exp(-d)
    acc = fq(0.0) + fq(60.0)
    for i in range(1, nq):
        acc += (4 if i % 2 else 2) * fq(i * hq)
    mq = cv["N_true"] * acc * hq / 3.0
    out.append(dict(key="capture_het", fa="شمار یافته‌های مشترک با دشواری نابرابر عیب‌ها ($cv=1$): میانگین شبیه‌سازی در برابر انتگرال دقیق", rel=(mm - mq) / mq,
                    se=sdm / len(ms) ** 0.5 / mq, n=len(ms), seed=het_seed, ind="same_exact_numeric",
                    diff="شبیه‌سازی نمونه می‌گیرد و انتگرال امید را عددی حساب می‌کند؛ هر دو همان مدل دشواری یکتاگاما با سقف احتمال ۱ را دارند، پس توافق درباره خود مدل چیزی نمی‌گوید"))
    # 10. the wall: this chapter's solver against the thickness Chapter 34 publishes
    import wall as w
    t34 = c.hv(34, "vault.wall_concrete.zone_a")
    out.append(dict(key="wall_ch34", fa="ضخامت دیوار", rel=(w.with_() - t34) / t34, se=None, n=None, ind="rerun",
                    diff="same relation, same inputs, another solver"))
    # 11. failure frequency on Chapter 42's curve: quadrature against sampled capacities (same model)
    import numpy as np
    import l_quake
    m42, haz = l_quake.curve()
    zs = np.logspace(math.log10(0.02), math.log10(6.0), 400)
    lam_ = np.array([haz(z) for z in zs])
    ad42 = c.hv(42, "seismic.pga_10000_a")
    quad = float(m42.pf_numeric(zs, lam_, ad42, 0.4))
    g = np.random.default_rng(4105)
    cap = ad42 * np.exp(0.4 * g.standard_normal(200000))
    h = np.exp(np.interp(np.log(cap), np.log(zs), np.log(lam_)))
    out.append(dict(key="quake_mc", fa="بسامد خرابی", rel=float(h.mean()) / quad - 1, se=float(h.std() / len(h) ** 0.5) / quad,
                    n=len(h), seed=4105, ind="same_exact_numeric", diff="sampled capacities against quadrature; same curve, same fragility"))
    return out


def main():
    rs = rows()
    json.dump(rs, open(ROOT + "/companion/ch41/expected/checks.json", "w", encoding="utf-8", newline="\n"), ensure_ascii=False, indent=1)
    r = Report()
    r.line("validation rows (rel = (route1 - route2) / route2)")
    for z in rs:
        se = "" if z["se"] is None else f"  se {z['se']:.2e} n {z['n']}"
        r.line(f"{z['key']:<12}{z['rel']:+11.2e}  {z['ind']:<18}{se}")
    r.save("companion/ch41/expected/checks.txt")


if __name__ == "__main__":
    main()
