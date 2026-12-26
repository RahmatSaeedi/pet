"""Validation of the chapter's numbers by a SECOND route. Every row says
what differs between the two routes and carries its «استقلال» class:
independent / consistency / re-run / same model, exact vs expanded /
same model, exact vs numerical. Output: expected/checks.txt and
expected/checks.json (read by gen_tables)."""
import json
import os
import numpy as np
import common as c
from common import Report, data, m, ROOT
import l_f_selflimit as lsl
import l_f_single as lst
import l_f_passive as lp
import l_g_margin as lgm
import l_c_hazard as hz
import we6_ccf as w6
import we8_feedback as w8


def rows():
    out = []
    a = c.a36("reliability")
    u1 = a["u1_per_demand"]
    # 1 Chapter 5 form
    m5 = c.ch5()
    worst = 0.0
    for b in a["beta_list"]:
        u = m.one_oo_two_unavail(u1, b)
        k = 1.0 - m5.identical_with_ccf(1.0 - u1, 2, b)
        worst = max(worst, abs(u - k) / u)
    out.append(("1oo2 with a common cause: this chapter against Chapter 5",
                m.one_oo_two_unavail(u1, 0.2),
                1.0 - m5.identical_with_ccf(1.0 - u1, 2, 0.2), "re-run",
                f"the same beta-factor form coded twice; largest relative "
                f"difference over the four betas {worst:.1e}; a re-run, "
                f"not a validation"))
    # 2 enumeration
    u23 = m.two_oo_three_unavail(u1, 0.1)
    en = w6.enumerate_unavail(u1, 0.1, 3, 2)
    out.append(("2oo3 at beta 0.1: closed form against enumeration of 8 states",
                u23, en, "consistency",
                "the closed form expands the binomial by hand; the "
                "enumeration sums the 8 train states with no algebra; the "
                "model and its common-cause term are shared"))
    # 3 standby
    lam, T = a["lam_du_per_h"], a["test_intervals_h"][-1]
    out.append(("standby unavailability at 8760 h: exact against lam T / 2",
                m.standby_unavail_exact(lam, T),
                m.standby_unavail_approx(lam, T),
                "same model, exact vs expanded",
                "the second route is the first term of the series of the "
                "first, so the gap is -lam T/3 by construction"))
    # 4 stuck rod
    all4, rws = lst.stuck_rod()
    w = max(rws, key=lambda t: -t[1])
    out.append(("three rods left after one rod fails: this chapter against "
                "Chapter 15", -w[2],
                c.hv(15, "rods.three.model") / c.beta_eff(), "re-run",
                "both read the Chapter 11 rod model on the present core map; "
                "shows only that the two chapters use the same core"))
    out.append(("share lost with one rod missing: rod model against Chapter "
                "15's Monte Carlo",
                c.hv(15, "rods.share_lost_with_one_missing.model"),
                c.hv(15, "rods.share_lost_with_one_missing.monte_carlo"),
                "independent",
                "diffusion-type rod model against a Monte Carlo core; same "
                "geometry and nuclear data family"))
    # 4b published pool calculation
    import l_e_compare as lc
    k = c.a36("kns2013")
    E1, E2, L1, t1, t2, t3 = lc.published()
    out.append(("published 5 MW pool, constant spent-fuel heat, 50 to 100 C",
                k["S2_d"], t2, "re-run",
                "the same relation M cp dT / P with the paper's volume, heat "
                "and temperatures; the difference is the water density"))
    out.append(("published 5 MW pool, core heat, 50 to 100 C: equilibrium "
                "core", k["S1_h"], t1[1], "independent",
                "the paper uses ANS-5.1 (1979) decay heat times 1.2; ours is "
                "the Chapter 22 summation times 1.2 with the history of the "
                "teaching core"))
    out.append(("published 5 MW pool, core heat, 50 to 100 C: 30 years "
                "without a stop", k["S1_h"], t1[2], "independent",
                "as the row above with an almost endless irradiation"))
    # 4b2 the same pool with other decay data
    import l_e_second as ls
    import l_e_dec as ld
    Eh = ld.heat_needed(ld.pool())
    for tag, a_d, rk in (("equilibrium core", ls.ans_times()[0], False),
                         ("equilibrium core and rack", ls.ans_times()[1], True)):
        out.append((f"time to 100 C, {tag}: ANS-5.1-1979 groups against the "
                    "summation", a_d,
                    ld.time_for_energy(Eh, "eq", rk) / 86400.0, "independent",
                    "fission-product decay data differ (23 exponential groups "
                    "of the 1979 standard against ENDF/B-VIII.0 summation); "
                    "history, U-239/Np-239, rack and water are shared"))
    # 4c bare element
    out.append(("bare element: Chapter 32 line sum against the mean photon "
                "energy", hz.bare_element(1.0),
                hz.bare_element_mean_energy(1.0)[1], "consistency",
                "same photon power; mu_en/rho of air is largest near "
                "0.5 MeV, so one mean energy gives too much"))
    # 5 decay energy, with a convergence estimate from four resolutions
    from scipy.integrate import quad as adaptive
    w22 = c.ch22()
    Ech22 = w22.energy(1.0e8)

    def tail_at_1ms():
        return c.P_NOM * float(w22.ratio(np.array([1.0e-3]))[0]) * 1.0e-3

    def f_log(x):
        return float(w22.ratio(np.array([np.exp(x)]))[0]) * np.exp(x)

    edges = np.linspace(np.log(1.0e-3), np.log(1.0e8), 12)
    Eref = tail_at_1ms() + c.P_NOM * sum(
        adaptive(f_log, lo, hi, epsabs=0, epsrel=1e-12, limit=200)[0]
        for lo, hi in zip(edges[:-1], edges[1:]))

    def trap(n):
        t = np.logspace(-3, 8, n)
        r = w22.ratio(t)
        return tail_at_1ms() + c.P_NOM * np.trapezoid(r, t)

    nodes = (1000, 2000, 4000, 8000)
    err = [abs(trap(n) - Eref) / Eref for n in nodes]
    order = float(np.log2(err[-2] / err[-1]))
    E = trap(8000)
    conv = ("trapezoid error against an adaptive quadrature (rel 1e-12) at "
            "%s nodes: %s, observed order %.1f; Chapter 22's own energy() "
            "uses 600 nodes and sits %+.1e from the adaptive value "
            "(base: adaptive); the part below 1e-3 s is a constant ratio"
            % ("/".join(str(n) for n in nodes),
               "/".join("%.1e" % e for e in err), order,
               (Ech22 - Eref) / Eref))
    out.append(("decay energy to 1e8 s: Chapter 22 energy() against a "
                "converged quadrature of its ratio", Ech22, E,
                "same model, exact vs numerical",
                "Chapter 22's 600-node energy against a 8000-node trapezoid "
                "of the same ratio function; " + conv))
    # 6 ANL peak
    sl = data.reg("hrr_safety13.anl_selflimited_leu")
    out.append(("self-limited peak power, 1.50 dollar ramp: ANL against this "
                "model", float(sl["p_peak_MW"]),
                lsl.run(1.0)["Ppk"] / 1e6, "independent",
                "published ANL value against this book's own point-kinetics "
                "plus lumped feedback; the feedback coefficients are ANL's "
                "but the solver and the thermal model are not"))
    out.append(("self-limited energy to the peak, 1.50 dollar ramp: ANL "
                "against this model", float(sl["e_peak_MJ"]),
                lsl.run(1.0)["Epk"] / 1e6, "independent",
                "same runs as the row above; the energy, which heats the "
                "fuel, agrees much less well than the peak power"))
    # 6b ANL peak with the benchmark scram (protected ramp)
    a150 = data.reg("hrr_kin12.anl_fast_leu_150")
    out.append(("protected-ramp peak power, 1.50 dollar ramp with scram: ANL "
                "against this model", float(a150["p_peak_MW"]),
                c.hv(37, "ria.fast_1p50.peak_MW"), "independent",
                "published ANL value against this book's own point-kinetics "
                "plus lumped feedback; scram delay and worth and the "
                "feedback coefficients are ANL's, the solver and the "
                "thermal model are not; agreement in the third digit from "
                "a different solver"))
    # 7 NF exponent
    s, P, p, pair = w8.fit()
    out.append(("peak power against feedback scale: Nordheim-Fuchs exponent "
                "against the fitted exponent", 1.0, p,
                "same model, exact vs expanded",
                "the analytic adiabatic result P_max ~ 1/gamma against a "
                "fit to full simulations with thermal lag; Nordheim-Fuchs "
                "is this model with delayed neutrons and heat transfer "
                "dropped, and agreement to five digits is an exact "
                "scaling of this model (one feedback scale multiplies "
                "both coefficients), a property of the model and not a "
                "measurement"))
    # 8 margin
    mod, anl = lgm.margins()[2], lgm.margins()[1]
    out.append(("ONB power ratio with the ANL factors: ANL published "
                "against Chapter 21's model", anl[0], mod[0], "independent",
                "published benchmark margin against this book's own "
                "correlation chain with the same factors; where ANL put "
                "the engineering factor is not stated"))
    # 9 passive
    rs = lp.rows()[2]
    rel = max(abs(x[4] - x[3]) / x[3] for x in rs)
    out.append(("natural-circulation rise: Chapter 22 table against "
                "P/(W cp)", rs[1][3], rs[1][4], "consistency",
                f"the table's own heat balance recomputed from its flow "
                f"and power; largest difference over six rows {rel:.1e}"))
    return out


def main():
    r = Report()
    js = []
    for name, a, b, cls, note in rows():
        rel = (b - a) / a
        r.line(name[:76])
        r.line(f"   {a:.6g}  {b:.6g}  rel {rel:+.2e}  [{cls}]")
        js.append({"name": name, "a": a, "b": b, "rel": rel, "cls": cls,
                   "note": note})
    p = os.path.join(ROOT, "companion", "ch36", "expected", "checks.json")
    with open(p, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(js, fh, ensure_ascii=False, indent=1)
    r.save("companion/ch36/expected/checks.txt")


if __name__ == "__main__":
    main()
