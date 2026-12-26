"""Chapter 32: wall balance of slow neutrons, puzzle, constants, Monte Carlo, chart."""
import json
import math
import os

import numpy as np
from scipy.integrate import quad

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(32, "model")
c = load(32, "common")


def hand():
    with open(os.path.join(ROOT, "companion", "ch32", "expected", "handover.json"), encoding="utf-8") as fh:
        return json.load(fh)


def test_albedo_and_escape_limits():
    assert m.thermal_albedo(1.0, 0.0) == 1.0                    # no absorption: all come back
    assert m.thermal_albedo(0.5, 0.1) < m.thermal_albedo(0.5, 0.05) < 1.0
    # the escape chance and the albedo belong together: 1 + alpha = 2 x escape at x = 0
    D, k = 0.7, 0.08
    assert abs(1 + m.thermal_albedo(D, k) - 2 * m.slow_escape(0.0, D, k)) < 1e-14


def test_slow_escape_against_finite_differences():
    # plane source at depth x in a thick wall, face with J_in = 0; march a matrix solution
    D, k, x0 = 0.6, 0.09, 6.0
    h, n = 0.02, 6000
    main = np.full(n, 2 * D / h**2 + D * k * k)
    lo = hi = -D / h**2
    # half cell at the face: outgoing partial current phi/4 + D phi'/2 with zero incoming -> loss phi/2
    main[0] = D / h**2 + D * k * k + 1 / (2 * h) / (1 + h / (4 * D))
    rhs = np.zeros(n)
    rhs[int(round(x0 / h - 0.5))] = 1.0 / h
    cp, dp = np.zeros(n), np.zeros(n)
    cp[0], dp[0] = hi / main[0], rhs[0] / main[0]
    for i in range(1, n):
        q = main[i] - lo * cp[i - 1]
        cp[i], dp[i] = hi / q, (rhs[i] - lo * dp[i - 1]) / q
    phi = np.zeros(n)
    phi[-1] = dp[-1]
    for i in range(n - 2, -1, -1):
        phi[i] = dp[i] - cp[i] * phi[i + 1]
    out = phi[0] / 2 / (1 + h / (4 * D))
    assert abs(out / m.slow_escape(x0, D, k) - 1) < 5e-3


def test_slow_return_is_the_integral_of_the_escape():
    s, D, k = 0.09, 0.6, 0.08
    v = quad(lambda x: s * math.exp(-s * x) * m.slow_escape(x, D, k), 0, np.inf)[0]
    assert abs(v / m.slow_return(s, D, k) - 1) < 1e-9


def test_room_flux_p():
    assert abs(m.room_flux(1e12, 1e6, 0.8, 0.3) / m.room_flux(1e12, 1e6, 0.8) - 0.3) < 1e-14


def test_vault_keys_are_ordered():
    h = {k: v["value"] for k, v in hand().items() if k.startswith("vault.thermal_flux")}
    lo, hi = h["vault.thermal_flux.measured_rule_low"], h["vault.thermal_flux.measured_rule_high"]
    assert lo < hi < h["vault.thermal_flux.room_balance"] < h["vault.thermal_flux.ceiling_all_slow"]


def test_gamma_constants_against_nistir_7092():
    for n, pub in (("Co-60", 0.3069), ("Ba-137m", 0.07728 / 0.9469945)):
        assert abs(c.gamma_K(n) / pub - 1) < 0.01


def test_puzzle_answer():
    p = load(32, "l_puzzle")
    r0 = p.pipe(0) / p.bolt(0)
    assert 1000 < r0 < 2000
    t = math.log(r0) / p.LAM
    assert 60 < t < 90 and abs(p.pipe(t) / p.bolt(0) - 1) < 1e-9
    assert p.bolt(120) / p.pipe(120) > 50
    # Mn-54: about 20 uGy/h at one year with the declared fast flux; cobalt stays the largest
    st = load(32, "l_e_struct")
    k = st.bolt_kerma(p.COOL)
    assert 18 < k["Mn-54"] < 22 and max(k, key=k.get) == "Co-60" and k["Co-60"] < 0.85 * sum(k.values())
    # the reaction rate by hand: atoms of Fe-54 x mean cross section x flux
    at = 10.0 * 0.05845 * 6.02214e23 / 55.845
    sat = at * 78.09e-27 * 1e13
    lam = math.log(2) / (312.05 * 86400)
    A = sat * (1 - math.exp(-lam * 40.14 * 86400)) * math.exp(-lam * 365.25 * 86400) / 1e6
    assert abs(A * c.gamma_K("Mn-54") / k["Mn-54"] - 1) < 0.03
    # a tenth of the cobalt does not change who wins in total
    tot = sum(v / c.lam(k) / 3600 for k, v in st.bolt_kerma(p.COOL).items())
    assert tot / 10 > 1000 * p.PIPE0 / p.LAM / 3600


def test_patient_monte_carlo_cache():
    r = load(32, "l_patient_mc").result()
    f = [r[k]["near_all"] for k in ("9", "12", "15")]
    assert f[0] > f[1] > f[2]                                   # a thicker body gives less
    far = r.pop("chest_1m")                                     # 112 cm from the axis: a bare point is closer to true
    assert far["ring"] == 112.0 and far["near_all"] > r["12"]["near_all"]
    for k, v in r.items():
        assert v["near_all"] > v["near_unc"] and v["se_near"] < 0.01
        R = float(k)
        assert abs(v["far_unc"] / m.uniform_cylinder_escape(0.0958, R) - 1) < 0.03


def test_chart_order():
    lc = load(32, "l_chart")
    at = lambda t: {k: v[1](t) for k, v in lc.SRC.items()}
    day, year = at(86400.0), at(365.25 * 86400.0)
    assert max(day, key=day.get) == "spent" and max(year, key=year.get) == "spent"
    assert at(1.0)["pipe"] > at(1.0)["f18"] and day["pipe"] < 1e-30


def test_daughter_made_during_irradiation():
    # march the two balance equations and compare with the closed form
    l1, l2, b, T = 0.0105, 0.1155, 0.876, 168.0                 # 1/h, about Mo-99 and Tc-99m
    n = 200000
    dt = T / n
    N1 = N2 = 0.0
    for _ in range(n):
        N1, N2 = N1 + dt * (1.0 - l1 * N1), N2 + dt * (b * l1 * N1 - l2 * N2)
    assert abs(l2 * N2 / (l1 * N1) / m.daughter_ratio(l1, l2, b, T) - 1) < 1e-4
    # afterwards: the pair at t = 0 returns the start values, and an empty daughter grows
    assert m.pair(1.0, 0.86, l1, l2, b, 0.0) == (1.0, 0.86) or abs(m.pair(1.0, 0.86, l1, l2, b, 0.0)[1] - 0.86) < 1e-12
    assert m.pair(1.0, 0.0, l1, l2, b, 5.0)[1] > 0


def test_molybdenum_capsule_falls_and_washed_column_rises():
    f = load(32, "l_f_targets")
    assert abs(f.R0 - 0.858) < 0.002
    cap = [sum(f.moly(h * 3600.0)) for h in (0, 1, 6, 24, 72)]
    assert all(a > b for a, b in zip(cap, cap[1:]))
    assert sum(f.moly(14.0 * 3600, 0.0)) > 1.3 * sum(f.moly(0.0, 0.0))


def test_pipe_uncollided_share():
    p = load(32, "l_d3_pipe")
    out = open(os.path.join(ROOT, "companion", "ch32", "expected", "l_d3_pipe.txt"), encoding="utf-8").read()
    share = float([x for x in out.splitlines() if x.startswith("share uncollided, all rays")][0].split()[-1])
    assert 0.59 < share < 0.62 and hasattr(p, "pipe_volume")


def test_published_target_neutrons():
    q = load(32, "l_h4_published")
    for code, y in (("MCNP6", 2.99e10), ("FLUKA", 3.21e10)):
        assert abs(q.spectrum(code)[1] * q.P["protons_per_s_uA"] / y - 1) < 0.005
        assert 2.6 < q.mean_energy(code) < 3.0 and 0.14 < q.share_above(code, 5.0) < 0.18
        assert q.share_above(code, 0.0) == 1.0 and q.share_above(code, q.EDGES[0]) > 0.95
    h = {k: v["value"] for k, v in hand().items()}
    w = "cyclotron.neutron_yield.whole_water_target."
    assert h[w + "measured_low"] < h[w + "measured_high"] < h[w + "simulated_low"] < h[w + "simulated_high"]


def test_caesium_134_estimate():
    g = load(32, "l_g5_cs134")
    assert abs(g.chain_yield(133) - 0.067) < 0.001              # the published cumulative yield is 6.7 %
    # no decay, no burnup of Cs-133: N4 = R x integral of N3, a lower order check
    a = g.added()
    assert 0.1 < a["low"]["1 a"][1] < a["high"]["1 a"][1] < 0.35
    assert a["high"]["30 a"][1] < 1e-3


def test_hot_cell_uses_the_activity_on_arrival():
    h = hand()
    k = h["hotcell.peak_kerma_yardstick.teaching_week"]["value"]
    f18 = 31.4 * math.exp(-c.lam("F-18") * 4800) * c.gamma_K("F-18") / 1e3
    assert f18 < k < 1.1 * f18
