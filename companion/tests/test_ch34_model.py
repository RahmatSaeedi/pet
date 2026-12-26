"""Chapter 34 model tests: hand-checked closed forms and the hand-over schema."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(34, "model")


def test_b_required_closed_form():
    assert abs(m.b_required(0.1, 2.5, 1.0, 1.0, 13.436) - 0.1 * 6.25 / 13.436) < 1e-12


def test_narrow_thickness_is_log_over_mu():
    mu = m.mu_lin("Pb")
    assert abs(m.narrow_x(0.05, "Pb") - math.log(20.0) / mu) < 1e-9


def test_doubling_workload_adds_ln2_over_mu():
    mu = m.mu_lin("Pb")
    d = m.narrow_x(0.025, "Pb") - m.narrow_x(0.05, "Pb")
    assert abs(d - math.log(2) / mu) < 1e-9


def test_archer_roundtrip():
    a, b, g = 1.543, -0.4408, 2.136
    x = m.archer_x(0.05, a, b, g)
    assert abs(m.archer_b(x, a, b, g) - 0.05) < 1e-9


def test_time_average_limits():
    assert abs(m.time_avg_factor(1e-6) - 1.0) < 1e-6
    lam = m.lam_per_min()
    assert abs(m.time_avg_factor(60) - (1 - math.exp(-lam * 60)) / (lam * 60)) < 1e-12


def test_pass_dose_scales_inverse_speed_and_distance():
    a = m.pass_dose_uSv(0.1345, 100.0, 0.8, 1.0, 1.0)
    assert abs(m.pass_dose_uSv(0.1345, 100.0, 1.6, 1.0, 1.0) - a / 2) < 1e-15
    assert abs(m.pass_dose_uSv(0.1345, 100.0, 0.8, 2.0, 1.0) - a / 2) < 1e-15


def test_finite_pass_tends_to_infinite():
    inf = m.pass_dose_uSv(0.1345, 100.0, 0.8, 1.0, 1.0)
    fin = m.pass_dose_finite_uSv(0.1345, 100.0, 0.8, 1.0, -1e9, 1e9, 1.0)
    assert abs(fin - inf) / inf < 1e-8


def test_vault_thickness_inverts_dose_rate():
    q, h, r0, lam = 6.24e11, 400.0, 2.0, 15.0
    t = m.vault_thickness_cm(q, h, r0, lam, 0.1, 1000.0, 1.0)
    rate = m.vault_dose_rate_mSv_h(q, h, r0, t, lam)
    assert abs(rate * 1000.0 - 0.1) / 0.1 < 1e-6


def test_mc_below_narrow_transmission_bound():
    r = m.mc_broad_beam("Pb", 1.0, n=20000, seed=3)
    assert r["B"] > r["unscattered"] * 0.5 and r["B"] > 0


def test_handover_six_fields():
    path = os.path.join(ROOT, "companion", "ch34", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        v = json.load(fh)
    assert len(v) >= 20
    for k, e in v.items():
        assert set(e) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert e["tag"] in ("a", "b", "c", "m"), k
        assert e["note"] and e["source"] and e["retrieved"], k


def test_layers_split_slab_equals_whole_slab():
    """Two 10 cm concrete layers are one 20 cm slab (same physics, boundary only)."""
    a = m.mc_layers([("concrete", 10.0), ("concrete", 10.0)], n=60000, seed=2)["B"]
    b = m.mc_broad_beam("concrete", 20.0, n=60000, seed=3)["B"]
    assert abs(a / b - 1) < 0.05


def test_layers_order_matters_and_product_rule_is_conservative():
    cf = m.mc_layers([("concrete", 10.0), ("Pb", 1.0)], n=60000, seed=2)["B"]
    lf = m.mc_layers([("Pb", 1.0), ("concrete", 10.0)], n=60000, seed=2)["B"]
    prod = (m.mc_broad_beam("concrete", 10.0, n=60000, seed=3)["B"]
            * m.mc_broad_beam("Pb", 1.0, n=60000, seed=3)["B"])
    assert cf < lf < prod


def test_transmission_curve_lies_between_the_published_fits_or_near_them():
    """Our curve against TG-108 as printed and the GATE fit of Oumano et al. 2025."""
    c = load(34, "common")
    for mat, x, tol in (("Pb", 2.0, 0.12), ("concrete", 20.0, 0.16)):
        b = c.b_of(x, mat)
        assert abs(c.archer_b(x, mat) / b - 1) < 0.05
        assert abs(m.archer_b(x, *c.gate(mat)) / b - 1) < tol
        assert b > math.exp(-m.mu_lin(mat) * x)


def test_vault_source_is_chapter_32_whole_water_target():
    v = load(34, "l_vault")
    cs, _, q = v.source()
    assert abs(q / 3.21e12 - 1) < 1e-3
    assert abs(cs["yield_n_per_p"] * 6.2415e12 / 3.21e10 - 1) < 1e-3


def test_dose_coefficient_is_the_folded_icrp74_value():
    for code in ("mcnp6", "fluka"):
        try:
            h = m.hstar_folded(code)
        except Exception:
            h = m.hstar_folded(code.upper())
        assert 380 < h < 405


def test_gamma_is_read_from_chapter_32_not_published_here():
    """D-942: Chapter 32 owns the F-18 air-kerma-rate constant."""
    path = os.path.join(ROOT, "companion", "ch34", "expected", "handover.json")
    with open(path, encoding="utf-8") as fh:
        v = json.load(fh)
    assert "gamma.F18_air_kerma" not in v
    p32 = os.path.join(ROOT, "companion", "ch32", "expected", "handover.json")
    with open(p32, encoding="utf-8") as fh:
        g32 = json.load(fh)["gammaK.F-18"]["value"]
    c = load(34, "common")
    assert c.GAMMA == g32


def test_maze_reflection_carries_one_over_pi():
    """A Lambert wall: the total returned share alpha is alpha/pi per steradian along the normal."""
    z = load(34, "l_maze")
    assert abs(z.cosine_integral() - math.pi) < 1e-6
    f = z.maze_ratio(0.3, 1.2, 3.0, (3.0, 4.0))
    assert abs(f - (0.36 / math.pi) ** 3 / (9 * 9 * 16)) < 1e-12
    assert abs(f / 1.16e-6 - 1) < 0.01
    assert abs(z.maze_ratio(0.6, 1.2, 3.0, (3.0, 4.0)) / f - 8) < 1e-9


def test_vault_with_fifteen_cm_and_with_two_exponentials():
    v = load(34, "l_vault")
    cs, _, q = v.source()
    t = v.wall_thickness(q, cs, 1.0, 1.0)
    assert abs(v.wrong_lambda(t, 15.0) - math.exp(t / 14 - t / 15)) < 1e-9
    assert abs(v.wrong_lambda(t, 15.0) / 2.63 - 1) < 0.01
    s = v.lambdas_scaled()
    assert 14.6 < s["measured, scaled, low"] < 14.8 and 15.1 < s["measured, scaled, high"] < 15.3
    n, g = v.two_components()(t)
    assert 0.7 < g / (n + g) < 0.85
    assert abs(v.solve_two(1.0) - t) < 8


def test_konheiser_like_with_like():
    v = load(34, "l_vault")
    ours, k = v.konheiser_case(14.0)
    assert abs(ours / (k["neutron_uSv_h"] + k["capture_gamma_uSv_h"]) - 1.57) < 0.05


def test_sky_falls_faster_than_inverse_square():
    r = load(34, "l_roof")
    rows = r.ch33_sky()
    k, lam, miss = r.sky_fit(rows)
    assert 110 < lam < 135 and miss < 0.15
    assert r.sky_response(200.0, rows) / r.sky_response(300.0, rows) > 1.4 * 2.25


def test_one_change_at_a_time_explains_gate_in_concrete_not_in_lead():
    """Point source and H*(10), each alone, in Chapter 33's own program."""
    g = load(34, "l_gate")
    c = load(34, "common")
    res = g.runs()
    for mat, x in g.WALLS:
        b = res[f"{mat}|beam|kerma"]["B"]
        assert abs(b / c.b_of(x, mat) - 1) < 0.03
    geo, qty, both = g.ratios(res, "concrete", "GATE paper")
    assert geo[0] > 1 and qty[0] > 1.03 and both[0] > 1.05
    assert abs(g.ratios(res, "Pb", "GATE paper")[2][0] - 1) < 0.05


def test_dosimeter_on_the_wall_and_on_the_clerk():
    st = load(34, "l_stack")
    down, up = st.all_rows()
    wall = down[0][1] * down[3][1] * up[0][1]
    assert abs(wall - 0.744) < 0.005
    assert abs(wall * down[1][1] * down[2][1] - 0.227) < 0.003
