"""Validation checks of Chapter 46.  Every row names what DIFFERS between the
two routes (D-928) and carries one of the four categories of D-935/D-949:
independent, consistency, re-run, exact-vs-expanded/numerical (same model).
Output: expected/checks.txt and expected/checks.json"""
from __future__ import annotations

import json
import math
import os

import numpy as np

import common as c
import l_hdc
import l_housner
from common import Report, m, ROOT

CATS = {
    "ind": "مستقل",
    "cons": "سازگاری",
    "rerun": "بازاجرا",
    "same": "همان مدل، دقیق در برابر عددی یا بسط‌یافته",
}


def run():
    L, h, b = c.POOL["half_length_m"], c.POOL["depth_m"], c.POOL["width_m"]
    rows = []

    def add(key, name_fa, a, b_, what_fa, cat, note=""):
        rows.append({"key": key, "name_fa": name_fa, "route_a": a, "route_b": b_,
                     "rel_diff": (a - b_) / b_ if b_ else None, "what_fa": what_fa,
                     "cat": cat, "note": note})

    # 1  impulsive mass: exact series vs FD
    grids, v, r, est = l_housner.fd_study(L, h)
    mi = m.mass_impulsive_ratio_series(L, h)
    add("mi_series_vs_fd", "جرم همراه دیوار $M_i/M$", mi, v[-1],
        "سری دقیق مدها در برابر حل تفاضل متناهی معادله لاپلاس روی شبکه ۸۰ در ۱۱۲" ,
        "same", f"fd_error_est={est:.3e}")
    # 2  mass conservation
    tot = mi + sum(m.mass_mode_ratio(n, L, h) for n in range(1, 20001))
    add("mass_conservation", "جمع جرم‌ها", tot, 1.0,
        "همان سری؛ بقای جرم میان مؤلفه همراه دیوار و مدها (هیچ ورودی تازه‌ای ندارد)", "cons")
    # 3  Housner quoted vs exact omega
    m0, m1, w1q = m.housner_quoted(L, h)
    # Housner (1957): another approximation (thin massless vertical membranes, p. 16) of the same ideal fluid
    for key, nm, a_, b_ in (("omega_quoted", "بسامد مد اول", w1q, m.omega_mode(1, L, h)),
                            ("m1_quoted", "جرم مواج $m_1/M$", m1, m.mass_mode_ratio(1, L, h)),
                            ("m0_quoted", "جرم همراه دیوار $M_i/M$", m0, mi)):
        add(key, nm, a_, b_, "رابطه تقریبی هاوزنر (۱۹۵۷) در برابر حل کامل همان آب آرمانی", "same")
    # 4  slab peak: series vs fd
    Hh = c.HYD
    dT = m.adiabatic_rise(Hh["heat_kJ_per_kg_cement"], Hh["cement_kg_m3"], c.RHO_C, c.CP)
    a = m.diffusivity(c.K_C, c.RHO_C, c.CP) * 86400.0
    pk, tp = m.peak_midplane(2.0, a, dT, Hh["tau_hydration_d"])
    res = []
    for nx in (10, 20, 40):
        ts, mid = m.slab_fd(2.0, a, dT, Hh["tau_hydration_d"], 12.0, nx)
        res.append(float(mid.max()))
    rr = (res[0] - res[1]) / (res[1] - res[2])
    est2 = (res[1] - res[2]) / (rr - 1.0)
    add("slab_peak", "اوج دمای دیوار دو متری، وجه‌ها ثابت", pk, res[-1],
        "سری مدها در برابر تفاضل متناهی صریح روی چهل بازه", "same",
        f"fd_error_est={est2:.3e}")
    # 5  thick-slab limit
    pk6, _ = m.peak_midplane(12.0, a, dT, Hh["tau_hydration_d"])
    add("adiabatic_limit", "حد بی‌دررو، دیوار ۱۲ متری", pk6, dT,
        "دیوار ۱۲ متری در برابر افزایش بی‌دررو (حد رابطه، نه محاسبه جدا)", "same")
    # 6  mixture f=0 vs Chapter 33
    med0, _ = m.hdc_medium(0.0)
    add("mixture_f0", "ضریب تضعیف خطی بتن در ۱ مگاالکترون‌ولت", float(med0.mu(1.0, "total")), c.mu33("concrete", "1MeV"),
        "همان کلاس و همان داده‌ها؛ فقط نشان می‌دهد ترکیب‌ساز درست وصل شده است", "rerun")
    # 7  conduction closed form vs tridiagonal solve
    t = c.POOL["wall_thickness_m"]
    mu_m = c.mu33("concrete", "1MeV") * 100.0
    q0 = m.heating_rate(c.GAM["psi_mid_MeV_cm2_s"], m.muen_conc_cm())
    nx = 600
    x = np.linspace(0, t, nx + 1)
    dx = x[1] - x[0]
    A = np.zeros((nx - 1, nx - 1))
    for i in range(nx - 1):
        A[i, i] = -2.0
        if i > 0:
            A[i, i - 1] = 1.0
        if i < nx - 2:
            A[i, i + 1] = 1.0
    rhs = -q0 * np.exp(-mu_m * x[1:-1]) / c.K_C * dx ** 2
    rhs[0] -= c.TEMPS["water_C"]
    rhs[-1] -= c.TEMPS["ambient_C"]
    Tn = np.linalg.solve(A, rhs)
    Tc = m.T_profile(x, t, c.TEMPS["water_C"], c.TEMPS["ambient_C"], q0, c.K_C, mu_m)
    add("conduction_bvp", "بیشینه دمای دیوار گرم‌شده", float(Tc.max()), float(Tn.max()),
        "فرم بسته در برابر حل عددی دستگاه سه‌قطری روی ۶۰۰ بازه", "same")
    # 8  energy balance
    muen = m.muen_conc_cm()
    xs = np.linspace(0, t, 20001)
    integ = np.trapezoid(q0 * np.exp(-mu_m * xs), xs)
    exact = q0 * (1 - math.exp(-mu_m * t)) / mu_m
    add("heat_balance", "انتگرال گرمایش", integ, exact,
        "انتگرال عددی ذوزنقه‌ای در برابر انتگرال بسته همان تابع", "cons")
    # 8b two-face flux balance: boundary derivatives of T against the source integral
    Tw_, Ta_ = c.TEMPS["water_C"], c.TEMPS["ambient_C"]
    cc_ = q0 / (c.K_C * mu_m ** 2)
    sl0 = (Ta_ - Tw_) / t + cc_ * (mu_m - (1 - math.exp(-mu_m * t)) / t)
    slL = (Ta_ - Tw_) / t - cc_ * (1 - math.exp(-mu_m * t)) / t + cc_ * mu_m * math.exp(-mu_m * t)
    flux_faces = c.K_C * sl0 - c.K_C * slL
    add("flux_balance", "شار گرمای دو وجه در برابر انتگرال چشمه", flux_faces, exact,
        "مشتق نیمرخ روی دو وجه (قانون فوریه) در برابر انتگرال چشمه حجمی؛ دو کمیت با هم فرق دارند، "
        "ولی از یک نیمرخ و یک معادله به دست می‌آیند", "cons")
    # 8c half-space similarity solution against the finite-slab modal series
    import l_extra
    td = 0.02
    xe = np.linspace(0.0, 0.2, 401)
    ser = l_extra.shock_profile(xe, td)
    from math import erfc
    dTs = c.TEMPS["water_C"] - c.TEMPS["ambient_C"]
    erf_prof = c.TEMPS["ambient_C"] + dTs * np.array(
        [erfc(xx / (2.0 * math.sqrt(l_extra.A_DAY * td))) for xx in xe])
    k_ = int(np.argmin(abs(xe - math.sqrt(l_extra.A_DAY * td))))
    add("erfc_halfspace", r"دمای عمق $\sqrt{a\tau}$ در $0.02$ روز", float(ser[k_]), float(erf_prof[k_]),
        "سری مدها در دیوار متناهی در برابر حل تشابهی نیم‌فضا؛ دو آرمانی‌سازی هندسی یک معادله",
        "same", f"max_abs_diff_K={float(np.max(abs(ser - erf_prof))):.3e}")
    # 8d mixture f = 0 at two more energies
    for tag_, en_ in (("0p511MeV", 0.511), ("2MeV", 2.0)):
        add("mixture_f0_" + tag_, f"ضریب تضعیف خطی بتن در {en_:g} مگاالکترون‌ولت",
            float(med0.mu(en_, "total")), c.mu33("concrete", tag_),
            "همان کلاس و همان داده‌ها در انرژی دیگر", "rerun")
    # 9  stress self-equilibrium
    Ee = c.E_PA * c.MECH["creep_factor"]
    Tw, Ta = c.TEMPS["water_C"], c.TEMPS["ambient_C"]
    T1 = m.T_profile(x, t, Tw, Ta, q0, c.K_C, mu_m)
    sf = m.thermal_stress_free(x, T1, Ee, c.NU, c.ALPHA)
    f_net = float(np.trapezoid(sf, x)) / (abs(sf).max() * t)
    mom = float(np.trapezoid(sf * (x - t / 2), x)) / (abs(sf).max() * t * t)
    add("stress_equilibrium_force", "نیروی خالص تنش آزاد (بی‌بعد)", f_net, 0.0,
        "انتگرال تنش رابطه روی ضخامت در برابر شرط تعادل صفر", "cons")
    # 10 cantilever moment by quadrature
    zz = np.linspace(0, h, 20001)
    Mq = np.trapezoid(m.p_hydro(zz) * (h - zz), zz)
    add("moment_quadrature", "گشتاور پایه دیوار", Mq, m.moment_per_width(h),
        "انتگرال عددی فشار ضرب در بازو در برابر فرم بسته گشتاور", "same")
    # 11 cubic law by integrating the parabola
    w = 0.2e-3
    dp = m.p_hydro(h)
    mu = c.LEAK["viscosity_Pa_s"]
    L_ = c.POOL["wall_thickness_m"]
    y = np.linspace(-w / 2, w / 2, 20001)
    u = dp / (2 * mu * L_) * ((w / 2) ** 2 - y ** 2)
    add("cubic_law", "دبی ترک", float(np.trapezoid(u, y)), m.crack_flow_per_length(w, dp, mu, L_),
        "انتگرال عددی سرعت سهمی در برابر فرم بسته قانون مکعبی", "same")
    # 12 crack width by quadrature
    phi = c.REIN["bar_diameter_mm"] * 1e-3
    rho_s, tau, Es = c.REIN["steel_ratio_eff"], c.REIN["bond_stress_MPa"] * 1e6, c.REIN["E_steel_GPa"] * 1e9
    lt = m.transfer_length(phi, c.FCT, rho_s, tau)
    s2 = m.first_crack_steel_stress(c.FCT, rho_s, Es / c.E_PA)
    xx = np.linspace(0, lt, 20001)
    eps_s = (s2 - 4.0 * tau * xx / phi) / Es
    eps_c = 4.0 * rho_s * tau * xx / (phi * c.E_PA)
    wq = 2.0 * float(np.trapezoid(eps_s - eps_c, xx))
    add("crack_quadrature", "عرض ترک اول", wq, lt * s2 / Es,
        "انتگرال عددی اختلاف کرنش فولاد و بتن در برابر فرم بسته عرض ترک", "same")
    # 13 sloshing period: deep and shallow limits
    T1x = m.period_mode(1, L, h)
    k1 = m.k_n(1, L)
    add("period_deep", "دوره مد اول", 2 * math.pi / math.sqrt(m.g_n() * k1), T1x,
        "حد آب عمیق در برابر رابطه دقیق؛ اختلاف نشان می‌دهد عمق ۷ متر هنوز اندکی بر دوره اثر دارد", "same")
    add("period_shallow", "دوره مد اول (آب کم‌عمق)", 4 * L / math.sqrt(m.g_n() * h), T1x,
        "حد آب کم‌عمق در برابر رابطه دقیق؛ در این عمق بسیار دور است", "same")
    # 14 vault wall: grid; energy; measured block
    import l_vaultwall as vw
    r1, r2 = vw.report(c.T_VAULT, n=30), vw.report(c.T_VAULT, n=120)
    add("vault_peak_grid", "اوج دمای مرکز دیوار دو متری (کلوین)", r1["peak"], r2["peak"],
        "همان ترازنامه با سی و با ۱۲۰ برش", "same")
    pk_, _ = m.peak_midplane(c.T_VAULT, a, dT, Hh["tau_hydration_d"])
    r3 = vw.report(c.T_VAULT, n=120, h_f=1e6)
    add("vault_vs_series", "اوج دمای مرکز، وجه‌ها در دمای ثابت", r3["peak"], pk_,
        "حل عددی با ضریب لایه بسیار بزرگ در برابر سری", "same")
    Ta_b = c.BLOCK["ambient_C"]          # excess over the air: a percentage of a Celsius number has no meaning
    for hh_, tc, tm in vw.block()["rows"][1:]:
        dk = tc - tm
        add(f"block_{hh_:g}h", f"مرکز بلوک، ساعت {hh_:g}: دمای بالاتر از هوا (کلوین)".translate(str.maketrans("0123456789", "۰۱۲۳۴۵۶۷۸۹")),
            tc - Ta_b, tm - Ta_b, f"محاسبه در برابر اندازه‌گیری، اختلاف ${dk:+.1f}$ کلوین؛ دو عدد گرما با اوج برازش شده‌اند، سرد شدن نه", "ind")
    # 14 cost of free vs clamped
    rep = Report()
    rep.line("Chapter 46 validation checks (relative difference on the second route)")
    rep.line("key                         route A        route B     rel diff  cat")
    for r_ in rows:
        rep.line(f"{r_['key']:<24} {r_['route_a']:13.6g}  {r_['route_b']:13.6g}  {('%+9.2e' % r_['rel_diff']) if r_['rel_diff'] is not None else '      n/a':>9}  {r_['cat']}")
    rep.save("companion/ch46/expected/checks.txt")
    out = {r_["key"]: r_ for r_ in rows}
    path = os.path.join(ROOT, "companion", "ch46", "expected", "checks.json")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    return rows


if __name__ == "__main__":
    run()
