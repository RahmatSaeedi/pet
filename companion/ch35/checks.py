"""Validation of the chapter's numbers by a SECOND route. Every row says what
differs between the two routes and carries its «استقلال» class:
independent / consistency / re-run / same model, exact vs numerical.
Output: expected/checks.txt and expected/checks.json (read by gen_tables)."""
import json
import math
import os
import random
import common as c
from common import Report, m, data, ROOT
import alara_opts as ao
import l_e_bladder as lb
import l_f_alara as la
import l_e_uncertainty as lu


def se_binom(p, n):
    """Standard error of a simulated proportion."""
    return math.sqrt(p * (1.0 - p) / n)


def rk4_bladder(f, k, lam, voids, horizon, dt=0.05):
    """Numerical ODE solution of the two pools; cumulated bladder activity."""
    b, bl, t, acc = f, 0.0, 0.0, 0.0
    vs = sorted(voids) + [horizon]
    vi = 0
    def rhs(b_, bl_):
        return -(lam + k) * b_, k * b_ - lam * bl_
    while t < horizon - 1e-12:
        h = min(dt, horizon - t, vs[vi] - t) if vs[vi] > t else min(dt, horizon - t)
        k1 = rhs(b, bl)
        k2 = rhs(b + 0.5 * h * k1[0], bl + 0.5 * h * k1[1])
        k3 = rhs(b + 0.5 * h * k2[0], bl + 0.5 * h * k2[1])
        k4 = rhs(b + h * k3[0], bl + h * k3[1])
        bl_new = bl + h / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
        acc += 0.5 * h * (bl + bl_new)      # trapezoid of the smooth bladder curve
        b += h / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
        bl = bl_new
        t += h
        if abs(t - vs[vi]) < 1e-9 and vs[vi] < horizon:
            bl = 0.0
            vi += 1
    return acc


def rows():
    out = []
    g, p = c.gamma_f18(), c.f18()
    # 1 mu_en interpolation vs the 500 keV table value
    t = data.nuclear()["photon_energy_absorption"]["mu_en_rho_cm2_g"]["air"]
    g500 = m.air_kerma_rate_constant(p["photons_per_decay"], 0.5, t[0])
    g511 = m.air_kerma_rate_constant(p["photons_per_decay"], 0.511, t[0])
    out.append(("Gamma F-18: log-log mu_en at 511 keV vs table value at 500 keV scaled "
                "to 511 keV photons", g, g511, "consistency",
                "the same table, one entry instead of an interpolation; tests the interpolation only"))
    out.append(("Gamma F-18: this chapter's re-computation vs Chapter 32 gammaK.F-18",
                c.gamma_f18(), c.gamma_own(), "re-run",
                "same formula and same table (1.9346 photons per decay, NIST mu_en air); the only "
                "difference is the photon energy, 0.511 MeV in Chapter 32 against m_e c^2 = 0.51099895 MeV here "
                "(2e-6 relative), which the interpolation damps to 1e-7; a re-run, not a validation"))
    # 2 line source numeric
    L, d, a = 0.04, 0.015, 250.0
    n = 4000
    h = L / n
    num = 0.0
    for i in range(n):
        x = -L / 2 + (i + 0.5) * h
        num += m.point_rate(g, a / n, math.hypot(d, x))
    out.append(("line source at 1.5 cm: closed form vs sum of 4000 point elements",
                m.line_rate(g, a, L, d), num, "same model, exact vs numerical",
                "analytic integral vs midpoint sum; the closed form IS the integral"))
    # 3 integrated dose
    ex = m.integrated_dose(g, 250.0, p["t_half_h"], 1.0, 1.0, 3.0)
    n = 20000
    hh = 2.0 / n
    f = lambda tt: m.point_rate(g, 250.0 * m.decay_factor(p["t_half_h"], tt), 1.0)
    tr = hh * (0.5 * f(1.0) + sum(f(1.0 + i * hh) for i in range(1, n)) + 0.5 * f(3.0))
    out.append(("dose 1 h to 3 h at 1 m: closed form vs trapezoid", ex, tr,
                "same model, exact vs numerical", "analytic integral vs trapezoid, 20000 steps"))
    # 4 bladder analytic vs RK4
    par = data.reg("ch35.bladder")
    lam = m.LN2 / p["t_half_min"]
    voids = [(2.0 + 3.0 * i) * 60.0 for i in range(10)]
    an = m.bladder_cumulated(par["urinary_fraction"], par["rate_per_min"], lam, voids, 1440.0)
    nu = rk4_bladder(par["urinary_fraction"], par["rate_per_min"], lam, voids, 1440.0)
    out.append(("bladder cumulated activity: closed form vs RK4 of the two ODEs", an, nu,
                "same model, exact vs numerical", "integrated formula vs step-by-step ODE solution with voiding resets"))
    # 5 optimum thickness
    av = data.reg("ch35.alara_value")
    so = data.reg("ch35.shield_options")
    s0 = so["persons"] * so["unshielded_mSv_per_person_a"] / 1000.0
    cy = la.C_CAPITAL_PER_MM * m.crf(av["discount_rate"], av["life_years"])
    ts = m.optimum_thickness(av["alpha_per_person_Sv"], s0, la.MU_PER_MM, cy)
    grid = min((la.curve(av["alpha_per_person_Sv"], s0, la.MU_PER_MM, cy, i * 0.0005), i * 0.0005)
               for i in range(0, 8001))[1]
    out.append(("optimal wall thickness: calculus vs grid search (step 0.0005 mm)", ts, grid,
                "same model, exact vs numerical", "derivative set to zero vs brute-force minimum"))
    # 6 lognormal exceedance vs Monte Carlo
    mon = data.reg("ch35.monitoring")
    cons = data.reg("ch35.constraint_budget")["worker_constraint_mSv_per_a"]
    random.seed(35)
    N = 400000
    mu_, sg = math.log(mon["median_mSv_per_a"]), math.log(mon["gsd"])
    hit = sum(1 for _ in range(N) if random.lognormvariate(mu_, sg) > cons)
    out.append(("P(annual dose > constraint): lognormal formula vs 400000 random draws",
                m.lognormal_exceed(mon["median_mSv_per_a"], mon["gsd"], cons), hit / N,
                "same model, exact vs numerical",
                "closed form (erf) vs random sampling (seed 35) of the same lognormal; tests the code, not the lognormal assumption",
                se_binom(hit / N, N), N))
    # 7 detection probability vs MC
    s_net = mon["badge_reading_sigma_mSv"] * math.sqrt(2.0)
    lc = m.critical_level(s_net)
    random.seed(36)
    hit = sum(1 for _ in range(N) if random.gauss(0.05, s_net) > lc)
    out.append(("P(recorded) at 0.05 mSv per month: formula vs 400000 simulated readings",
                m.detect_probability(0.05, s_net), hit / N,
                "same model, exact vs numerical",
                "closed Gaussian formula vs simulated readings of the same noise model; tests the code, not the Gaussian assumption",
                se_binom(hit / N, N), N))
    # 8 whole-body bounds vs Chapter 2
    d2 = data.reg("fdg.admin_activity_MBq")
    lo = m.mean_whole_body_dose(d2 * 1e6, p["t_half_s"], p["beta_frac"] * p["beta_mean_mev"], 75.0) * 1e3
    out.append(("whole-body dose, positron only, 250 MBq: this chapter vs Chapter 2 printed 1.23 mGy",
                lo, 1.23, "re-run", "same formula as Chapter 2 (a stated re-run, not a validation)"))
    # 9 containment: toy bounds vs FDG
    e_toy_mid = math.sqrt(m.mean_whole_body_dose(1, p["t_half_s"], p["beta_frac"] * p["beta_mean_mev"], 75.0)
                          * m.mean_whole_body_dose(1, p["t_half_s"], p["beta_frac"] * p["beta_mean_mev"]
                                                   + p["photons_per_decay"] * p["e_ph_mev"], 75.0))
    cE = data.reg("dose_coeff.fdg_icrp128") * 1e-3 / 1e6        # Sv/Bq
    out.append(("FDG coefficient (ICRP 128) vs geometric mean of the toy bounds, Sv/Bq",
                cE, e_toy_mid, "independent",
                "published biokinetics and phantom vs uniform-body physical decay: agreement only to a factor, a plausibility check"))
    # 10 break-even
    rws, alpha, crf = ao.options()
    by = {o["name"]: o for o in rws}
    dC = by["B"]["annual"] - by["A"]["annual"]
    dS = by["A"]["S_pmSv"] - by["B"]["S_pmSv"]
    ab = m.break_even_alpha(dC, dS)
    tot_a = by["A"]["annual"] + ab * by["A"]["S_pmSv"]
    tot_b = by["B"]["annual"] + ab * by["B"]["S_pmSv"]
    out.append(("break-even alpha: total cost of A vs B evaluated at alpha*", tot_a, tot_b,
                "consistency", "substitution back into the definition of total cost"))
    # 11 uncertainty: Monte Carlo against first-order propagation
    unc = data.reg("ch35.uncertainty")
    S = lu.summary(dict(par), unc)
    mc = lu.percentile(S["xs"], 0.95) / lu.percentile(S["xs"], 0.05)
    out.append(("bladder dose, 95th/5th percentile ratio: Monte Carlo vs first-order formula",
                mc, math.exp(2 * 1.645 * S["s_tot"]), "same model, exact vs expanded",
                "full nonlinear sampling vs linearisation in the logarithm of each input"))
    # 12 allowed probability: erf formula vs sampling of the dose factor only
    rb = data.reg("ch35.robust_alara")
    so2 = data.reg("ch35.shield_options")
    cons2 = data.reg("ch35.constraint_budget")["worker_constraint_mSv_per_a"]
    cutoff = cons2 / (so2["unshielded_mSv_per_person_a"] * so2["options"]["A"]["transmission"])
    rng = random.Random(37)
    NN = 200000
    hit = sum(1 for _ in range(NN)
              if math.exp(rng.gauss(0.0, math.log(rb["dose_gsd"]))) <= cutoff)
    out.append(("P(wall A meets the constraint): erf formula vs 200000 random draws",
                m.norm_cdf(math.log(cutoff) / math.log(rb["dose_gsd"])), hit / NN,
                "same model, exact vs numerical",
                "closed form vs sampling of the dose factor with its own seed; tests the code, not the lognormal assumption",
                se_binom(hit / NN, NN), NN))
    # 13 effective dose per kerma through the fluence table and our own mu_en
    k_fl = data.constant("me_c2_MeV") * m.MEV_J * c.muen_air_511() * 1e3 * 1e12   # pGy cm2
    out.append(("effective dose per air kerma at 511 keV, from the front: table vs fluence table over our own kerma",
                c.effective_per_kerma(), data.reg("ch35pub.effective_per_fluence_511keV") / k_fl, "consistency",
                "kerma per fluence from NIST mu_en here, from the publication there; the body calculation is the same"))
    # 14 yearly sum with censored readings: closed form vs simulation
    import l_g_zeros as lz
    sn, lc2 = lz.setup()
    st = lz.simulate(0.02, sn, lc2)[1]
    out.append(("yearly sum, below-threshold readings replaced by half the threshold: formula vs 20000 simulated years",
                lz.expected_sum(0.02, 0.5 * lc2, sn, lc2), st[0], "same model, exact vs numerical",
                "closed form vs simulated readings of the same noise model", st[1] / math.sqrt(20000), 20000))
    # 15 the hidden year: closed form vs simulation
    d = lz.hidden_per_month(sn, lc2)
    rng = random.Random(352)
    NY = 200000
    hit = sum(1 for _ in range(NY) if all(rng.gauss(d, sn) < lc2 for _ in range(12)))
    out.append(("P(twelve readings below the threshold) at the hidden-year dose: 0.05 vs 200000 simulated years",
                0.05, hit / NY, "same model, exact vs numerical",
                "bisection on the closed form vs simulated years", se_binom(hit / NY, NY), NY))
    # 16 the patient at half a metre: photons that leave without a collision
    import near_body as nb
    q = c.load(32, "common").reg("patient_mc")
    mu_w = float(c.load(33, "model").make_medium("water").mu(0.51099895))
    v = [x for x in nb.table() if x["ring_cm"] == 50.0][0]
    un = nb.uncollided_by_integral(50.0, q["ring_half_height_cm"], q["length_cm"], mu_w)
    out.append(("patient at 0.5 m, uncollided part of f: sum over the cylinder vs Monte Carlo",
                un, v["unc"], "same model, exact vs numerical",
                "point-by-point attenuation and distance vs random photons; the body model is the same"))
    return out


def main():
    r = Report()
    js = []
    for tup in rows():
        name, a, b, cls, note = tup[:5]
        se, n = tup[5:7] if len(tup) > 5 else (None, None)
        rel = (b - a) / a
        r.line(name[:76])
        r.line(f"   {a:.6g}  {b:.6g}  rel {rel:+.2e}  [{cls}]")
        d = {"name": name, "a": a, "b": b, "rel": rel, "cls": cls, "note": note}
        if se is not None:
            d.update({"se": se, "n": n, "diff_over_se": (b - a) / se})
            r.line(f"   se {se:.3e} at N = {n}, difference {(b - a) / se:+.2f} se")
        js.append(d)
    p = os.path.join(ROOT, "companion", "ch35", "expected", "checks.json")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(js, fh, ensure_ascii=False, indent=1)
    r.save("companion/ch35/expected/checks.txt")


if __name__ == "__main__":
    main()
