"""Chapter 25 model tests (hand-checked closed forms)."""
import math

import numpy as np

from homayoun.chapters import load

m = load(25, "model")


def test_two_step_matches_ode_limit():
    # b -> 0: N2 = p n0 (1 - e^{-a t}) / a
    got = m.two_step(1.0, 1e-6, 0.0, 2e-6, 1e6)
    assert abs(got - 1e-6 * (1 - math.exp(-2.0)) / 2e-6) < 1e-12


def test_degenerate_limit():
    a = 2e-6
    near = m.two_step(1e20, 1e-7, a * (1 + 1e-9), a, 1e6)
    exact = m.two_step(1e20, 1e-7, a, a, 1e6)
    assert abs(near - exact) / exact < 1e-6
    assert abs(exact - 1e-7 * 1e20 * 1e6 * math.exp(-2.0)) / exact < 1e-12


def test_tmax_and_nmax():
    b, a = 6.0e-7, 1.4e-6
    t = m.t_max(b, a)
    assert abs(t - math.log(a / b) / (a - b)) < 1e-6
    n = m.n_max(1.0, 1e-6, b, a)
    assert abs(n - m.two_step(1.0, 1e-6, b, a, t)) / n < 1e-12
    rho = b / a
    assert abs(n - 1e-6 / a * rho ** (rho / (1 - rho))) / n < 1e-12


def test_tangent_condition():
    lam, tau = 1.0e-6, 86400.0
    T = m.optimum_simple_rate(lam, tau)
    assert abs(math.exp(lam * T) - (1 + lam * (T + tau))) < 1e-9


def test_array_input():
    t = np.array([0.0, 1e5, 1e6])
    v = m.two_step(1.0, 1e-6, 5e-7, 1e-6, t)
    assert v[0] == 0.0 and v[2] > v[1] > 0


def test_handover_keys():
    import json
    import os
    from homayoun.report import ROOT
    p = os.path.join(ROOT, "companion", "ch25", "expected", "handover.json")
    d = json.load(open(p, encoding="utf-8"))
    for k, v in d.items():
        # six-field schema; convention: `retrieved` is the date the value was
        # (re)computed or read, for computed values as well as data.
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k       # D-936 four states
        # assumption (c) = the basis block; every other key is computed (m)
        assert v["tag"] == ("c" if ".basis." in k else "m"), k
    assert 4000 < d["lu_direct.Lu-177.phi_th_trap.eob.A_GBq"]["value"] < 6000


def _keys():
    import json
    import os
    from homayoun.report import ROOT
    p = os.path.join(ROOT, "companion", "ch25", "expected", "handover.json")
    return json.load(open(p, encoding="utf-8"))


def test_delivery_key_and_basis_keys():
    d = _keys()
    assert not any(".del60h." in k for k in d)
    pre = "lu_direct.Lu-177.phi_th_trap"
    assert d[pre + ".delivery.A_GBq"]["value"] < d[pre + ".eob.A_GBq"]["value"]
    assert d[pre + ".basis.target_mass_mg"]["value"] == 10
    assert d[pre + ".basis.t_irr_d"]["value"] == 7
    assert d["lu_yb.Lu-177.phi_th_trap.basis.target_mass_mg"]["value"] == 1000
    assert d["mo_ng.Mo-99.phi_th_trap.basis.target_mass_mg"]["value"] == 5000


def test_activity_over_mass_scales_with_basis():
    # A (GBq) is for the whole target: A / m is the activity per mg of the
    # FRESH lutetium; the specific activity is per mg of what is left and larger
    d = _keys()
    pre = "lu_direct.Lu-177.phi_th_trap"
    per_fresh = d[pre + ".eob.SA_GBq_per_mg_Lu_initial"]["value"]
    a = d[pre + ".eob.A_GBq"]["value"]
    assert abs(per_fresh - a / d[pre + ".basis.target_mass_mg"]["value"]) / per_fresh < 1e-3
    sa = d[pre + ".eob.SA_GBq_per_mg_Lu"]["value"]
    assert 1.05 < sa / per_fresh < 1.08
    assert d[pre + ".delivery.SA_GBq_per_mg_Lu"]["value"] < sa


def test_simple_optimum_ordering_by_half_life():
    # shorter-lived product, shorter optimum (sqrt(2 tau/lam) ordering)
    t_cu = m.optimum_simple_rate(math.log(2) / (12.7 * 3600), 86400.0)
    t_i = m.optimum_simple_rate(math.log(2) / (8.025 * 86400), 86400.0)
    assert t_cu < t_i


# --- added in the v5 rewrite (2026-12-11) -----------------------------------
def test_trap_f_mean_and_centre():
    """f = 23 is the trap mean (Ch 17 Monte Carlo); the centre uses 35."""
    p = m.positions()
    assert p["trap"]["f"] == 23.0
    assert p["trap_centre"]["f"] == 35.0
    assert p["core"]["f"] == 5.4


def test_lu176_rate_equals_chapter_18():
    """Ch 18 publishes 5.94e-7 /s for the Lu-176 capture rate in the trap."""
    c = load(25, "common")
    r = c.r_ng("Lu-176", "trap")
    assert abs(r / 5.94e-7 - 1.0) < 1e-3


def test_chapter_17_reconciliation():
    """With Chapter 17's flux factor the hand-over activity per mg Lu-176
    lands on Chapter 17's 0.8027 TBq/mg; without it the difference is the
    named +2.9 %."""
    d = load(25, "l_lu_compare").solve()
    assert abs(d["rows"][-1][1] / d["ch17"] - 1.0) < 1e-3
    assert abs(d["rows"][0][1] / d["ch17"] - 1.0289) < 2e-3


def test_lu175_isomer_population_is_evaluated():
    v = m.data.nuclear()["activation_ch25"]["lu175_isomer_population"]
    assert v["tag"] == "a"
    assert abs(float(v["value"]) - 0.870) < 1e-9
    assert "ENSDF" in v["source"]


# --- added in round two (2026-12-23) ----------------------------------------
SA_FREE = 4109.4
M175, M176, M177 = 174.9408, 175.9427, 176.9438     # AME, typed on purpose


def _hand_sa(theta, T_d):
    """Specific activity per mg of the lutetium LEFT by pencil: e^{-bT} and the
    two-step N(T); the lutetium that is gone is what neither term holds."""
    b, p, a = 0.05134, 0.05117, 0.11805               # 1/d, as printed
    n6 = math.exp(-b * T_d)
    n7 = p / (a - b) * (math.exp(-b * T_d) - math.exp(-a * T_d))
    left = (1 - theta) + theta * (n6 + n7)
    x = theta * n7 / left
    mbar = ((1 - theta) * M175 + theta * (n6 * M176 + n7 * M177)) / left
    return left, x, x * M177 / mbar * SA_FREE


def test_specific_activity_is_per_lutetium_left():
    """Program against pencil, 60 % and pure Lu-176, 7 d and at t*."""
    sa = load(25, "l_e_sa")
    c = load(25, "common")
    for theta, T in ((0.60, 7.0), (0.60, 12.48), (0.60, 21.0), (1.0, 7.0), (1.0, 12.48)):
        _, a, n = sa.lu_direct_eob(theta, T * c.DAY)
        left, x, val = _hand_sa(theta, T)
        assert abs(c.lu_left(n)["atoms"] / a["n_total"] - left) < 5e-3
        assert abs(c.lu_left(n)["x177"] / x - 1) < 1e-2
        assert abs(c.sa_lu_left(n) / val - 1) < 1e-2


def test_two_maxima_on_two_days():
    """The activity peaks near 12.5 d, the specific activity near 17 d; pure
    Lu-176 passes one quarter at t* and stays below rho = b/a."""
    sa = load(25, "l_e_sa")
    c = load(25, "common")
    day, val = sa.day_of_max_sa(0.60)
    assert 16.8 < day < 17.6 and 685 < val < 705
    x = [c.lu_left(sa.lu_direct_eob(1.0, t * c.DAY)[2])["x177"] for t in (12.48, 40, 80)]
    assert 0.29 < x[0] < 0.31
    assert max(x) < 0.4349


def test_yb_route_uses_the_real_molar_mass():
    d = _keys()
    v = d["lu_yb.Lu-177.phi_th_trap.eob.SA_over_SAfree"]["value"]
    assert abs(v - 1 / 1.0249) < 1e-3                 # x177 = 1/(1 + 0.0249)
    assert v < 1


def test_gold_198_burns():
    """Au-198: sigma 26 000 b halves the 7 d activity in the trap."""
    tr = load(25, "l_f_trace")
    c = load(25, "common")
    args = (0.1, 10.0, "Au", "Au-197", "Au-198", 1.0, 7 * c.DAY)
    lam, brn = math.log(2) / 2.6941, 26000e-24 * 1.5887e14 * 86400
    r = (98.65 + 1550 / 23) * 1e-24 * 1.5887e14 * 86400
    n = 0.1e-6 * 10e-3 * 6.02214e23 / 196.967
    a = lam + brn
    hand = lam / 86400 * n * r * (math.exp(-r * 7) - math.exp(-a * 7)) / (a - r)
    got = tr.trace_activity(*args)
    assert abs(got / hand - 1) < 1e-2
    assert 0.47 < got / tr.trace_activity(*args, burn=False) < 0.52
    core = tr.trace_activity(*args, position="core")
    assert abs(core / got - 0.79) < 0.01


def test_thin_target_thickness():
    """N sigma = 0.1 with the Maxwell average, g and Lu-175 at 311 K."""
    e = load(25, "l_e_enrich")
    for th, mg in ((0.02586, 286.0), (0.60, 15.2), (0.99, 9.2)):
        s = math.sqrt(math.pi) / 2 * math.sqrt(293.15 / 311.15) * (
            th * 1.828 * 2020 + (1 - th) * 23.3)
        hand = 0.1 * 174.967 / (6.02214e23 * s * 1e-24) * 1e3
        assert abs(e.thin_limit_mg_cm2(th) / hand - 1) < 1e-2
        assert abs(e.thin_limit_mg_cm2(th) / mg - 1) < 1e-2


def test_published_measurement_82_percent():
    """Dash et al. 2015: 1108 GBq/mg, 82 %, 1.2e14, 21 d. The chapter's rate
    gives 20 % less; the rate factor of that review, k = 2.5, gives the value."""
    e = load(25, "l_e_published")
    c = load(25, "common")
    k, n = e.lu_case(0.82, 1.2e14, 21.0)
    assert abs(k - 1.851) < 2e-3
    assert abs(c.sa_lu_left(n) / 883 - 1) < 5e-3
    _, n = e.lu_case(0.82, 1.2e14, 21.0, k=2.5)
    assert abs(c.sa_lu_left(n) / 1108 - 1) < 0.01


def _fa_to_float(s):
    t = s.strip().strip("$").replace("−", "-").replace("+", "")
    return float(t.translate(str.maketrans("۰۱۲۳۴۵۶۷۸۹٫", "0123456789.")))


def test_puzzle_table_in_the_text_is_the_program():
    """The weekly balance printed in the answer of the opening puzzle."""
    import os
    from homayoun.report import ROOT
    path = os.path.join(ROOT, "chapters", "25", "_25-w2-summary.qmd")
    rows = {}
    for line in open(path, encoding="utf-8"):
        cells = [x.strip() for x in line.strip().strip("|").split("|")]
        if cells[0] in ("اول", "دوم", "سوم") and len(cells) == 6:
            rows[cells[0]] = [_fa_to_float(x) for x in cells[1:]]
    weeks = load(25, "l_c_puzzle").weekly()
    assert len(rows) == 3
    for name, w in zip(("اول", "دوم", "سوم"), weeks):
        want = [w["made"], w["decayed"], w["burnt"], w["change"], w["eob"]]
        for a, b in zip(rows[name], want):
            assert abs(a - b) < 0.0051, (name, a, b)
        assert abs(w["made"] - w["decayed"] - w["burnt"] - w["change"]) < 1e-6
    assert weeks[2]["made"] < weeks[1]["made"]
    assert weeks[2]["decayed"] < weeks[1]["decayed"]   # nobody took more
