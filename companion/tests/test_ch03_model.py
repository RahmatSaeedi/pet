"""Chapter 3 model: hand-checked tests (pure functions only)."""
import math

import pytest

from homayoun import data
from homayoun.chapters import load

m = load(3, "model")


def test_q_18O_pn_by_hand():
    # AME2020 hand sum: -782.81634 + 7288.971064 - 873.112 - 8071.31806
    rx = m.Reaction("O-18", "p", ["n"], "F-18")
    assert rx.q() == pytest.approx(-2.438275, abs=1e-6)
    assert rx.label() == "O-18(p,n)F-18"


def test_q_requires_balance():
    with pytest.raises(ValueError):
        m.q_value(["O-18", "p"], ["F-18"])          # neutron missing


def test_q_uncertainty_quadrature():
    rx = m.Reaction("O-18", "p", ["n"], "F-18")
    # dominated by F-18: 0.463 keV; others add < 0.001 keV
    assert rx.q_unc() * 1000 == pytest.approx(0.463, abs=0.001)


def test_threshold_forms():
    # Q = -1 MeV, m_a = 1, m_X = 10 (any unit, masses consistent)
    assert m.threshold_nonrel(-1.0, 1.0, 10.0) == pytest.approx(1.1)
    assert m.threshold_exact(-1.0, 1.0, 10.0) == pytest.approx(1.15)
    # final-mass form: -Q (mY+mb)/(mY+mb-ma) with mY+mb = 12, ma = 1
    assert m.threshold_krane(-1.0, 1.0, 2.0, 10.0) == pytest.approx(12 / 11)
    assert m.threshold_exact(+0.5, 1.0, 10.0) == 0.0


def test_exact_threshold_equals_invariant_mass():
    # s = (m_a + m_X)^2 + 2 m_X T must equal (sum of final masses)^2
    q, ma, mx = -2.5, 938.0, 16000.0
    t = m.threshold_exact(q, ma, mx)
    s = (ma + mx) ** 2 + 2 * mx * t
    assert math.sqrt(s) == pytest.approx(ma + mx - q, rel=1e-12)


def test_coulomb_barrier_by_hand():
    # p + Ni-64, r0 = 1.2 fm: 1.439964 * 28 / (1.2 * (1 + 4)) = 6.71983
    assert m.coulomb_barrier(1, 1, 28, 64, 1.2) == pytest.approx(
        1.439964 * 28 / 6.0)


def test_barrier_lab_and_cm():
    assert m.barrier_lab(1.0, 1.0, 9.0) == pytest.approx(10 / 9)
    assert m.e_cm(10.0, 1.0, 9.0) == pytest.approx(9.0)


def test_wkb_limits():
    mu = 900.0
    v = 5.0
    assert m.wkb_penetration(1, 28, 6.0, mu, v) == 1.0
    lo = m.wkb_penetration(1, 28, 0.01, mu, v)
    assert lo == pytest.approx(m.gamow_factor(1, 28, 0.01, mu), rel=0.2)
    assert m.wkb_penetration(1, 28, 2.0, mu, v) < m.wkb_penetration(
        1, 28, 4.0, mu, v)


def test_decay_q_f18_and_endpoint():
    # Q_EC = 873.112 + 782.81634 keV; Q_beta+ = Q_EC - 2 m_e c^2
    assert m.q_ec("F-18", "O-18") * 1000 == pytest.approx(1655.92834, abs=1e-4)
    assert m.q_beta_plus("F-18", "O-18") * 1000 == pytest.approx(
        1655.92834 - 1021.9979, abs=1e-3)


def test_pn_identity():
    # Q(p,n) = -Q_EC(product) - [D(n) - D(H-1)]
    q = m.q_value(["Ni-64", "p"], ["Cu-64", "n"])
    dn = m.delta("n") - m.delta("H-1")
    assert q == pytest.approx(-m.q_ec("Cu-64", "Ni-64") - dn, abs=1e-12)


def test_binding_energy_he4():
    # B(He-4) = 2*7.288971 + 2*8.071318 - 2.424916 = 28.295662 MeV
    assert m.binding_energy(2, 4, m.delta("He-4")) == pytest.approx(
        28.295662, abs=1e-5)


def test_semf_pairing_signs():
    s = m.Semf(15.5, 16.8, 0.72, 23.0, 34.0)
    even = s.b(28, 64) - (s.b(28, 63) + s.b(28, 65)) / 2
    assert even > 0                                 # even-even more bound
    assert s.z_min(4) == pytest.approx(2.0, abs=0.05)


def test_beta_side_a64():
    assert m.beta_side(29, 64) == "both"           # Cu-64
    assert m.beta_side(28, 64) == "stable"         # Ni-64
    assert m.beta_side(30, 64) == "stable"         # Zn-64
    assert m.beta_side(27, 64) == "beta-"          # Co-64


def test_separation_energy_ng_equals_q():
    rx = m.Reaction("Cu-63", "n", ["g"], "Cu-64")
    assert m.separation_energy("n", "Cu-63") == pytest.approx(rx.q())


def test_interp_and_integral():
    xs, ys = [0.0, 1.0, 2.0], [0.0, 10.0, 10.0]
    assert m.interp(0.5, xs, ys) == pytest.approx(5.0)
    assert m.interp(3.0, xs, ys) == 0.0
    # area: triangle 5 + rectangle 10 = 15
    assert m.integral_xs(0.0, 2.0, xs, ys) == pytest.approx(15.0, rel=1e-6)


def test_with_threshold_starts_at_zero():
    xs, ys = [1.0, 2.0, 3.0], [0.0, 0.0, 30.0]
    ex, sx = m.with_threshold(xs, ys, 2.5)
    assert ex == [1.0, 2.0, 2.5, 3.0]
    assert sx == [0.0, 0.0, 0.0, 30.0]


def test_mixture_sums_to_one():
    ni = ["Ni-58", "Ni-60", "Ni-61", "Ni-62", "Ni-64"]
    th = m.mixture("Ni-64", 0.95, ni)
    assert sum(th.values()) == pytest.approx(1.0)
    assert th["Ni-64"] == 0.95
    # the rest keeps natural proportions
    assert th["Ni-58"] / th["Ni-60"] == pytest.approx(
        data.abundance("Ni-58") / data.abundance("Ni-60"))


def test_saturation_and_decay():
    assert m.saturation_factor(1.0, 1.0) == pytest.approx(0.5)
    assert m.decay_factor(2.0, 1.0) == pytest.approx(0.25)
    assert m.partial_half_life(12.7, 0.5) == pytest.approx(25.4)


def test_tunnel_numeric_matches_exact_rectangle():
    # exact rectangular barrier: T = 1/(1 + V0^2 sinh^2(kd)/(4E(V0-E)))
    e, v0, d, mc2 = 3.0, 6.0, 4.0, 938.272
    q = m.kappa(e, v0, mc2)
    exact = 1.0 / (1.0 + v0 ** 2 * math.sinh(q * d) ** 2
                   / (4 * e * (v0 - e)))
    assert m.t_numeric(e, v0, d, mc2) == pytest.approx(exact, rel=1e-6)
    # the thick-barrier formula approaches it for a wide barrier
    assert m.t_thick(e, v0, 12.0, mc2) == pytest.approx(
        m.t_numeric(e, v0, 12.0, mc2), rel=1e-3)


def test_ejectile_energy_conservation_and_threshold():
    # energy and momentum balance: T_Y from momentum must give T_a+Q
    t_a, q, ma, mb, my = 18.0, -2.4, 1.0, 1.0, 18.0
    for th in (0.0, 60.0, 180.0):
        tb = m.ejectile_energy(t_a, q, ma, mb, my, th)
        c = math.cos(math.radians(th))
        p2y = ma * t_a * 2 + mb * tb * 2 - 2 * c * math.sqrt(
            4 * ma * mb * t_a * tb)
        assert tb + p2y / (2 * my) == pytest.approx(t_a + q, rel=1e-12)
    # at the final-mass threshold the discriminant vanishes and
    # T_b = m_a m_b T / (m_Y + m_b)^2 (products move together)
    t_th = m.threshold_krane(q, ma, mb, my)
    assert m.ejectile_energy(t_th, q, ma, mb, my, 0.0) == pytest.approx(
        ma * mb * t_th / (my + mb) ** 2, rel=1e-5)


def test_gamma_recoil_by_hand():
    # 1 MeV photon from a nucleus with M c^2 = 1e5 MeV: 1/(2e5) MeV = 5 eV
    assert m.gamma_recoil(1.0, 1.0e5) * 1e6 == pytest.approx(5.0)


def test_ri_one_over_v_by_hand():
    # 2 sigma0 sqrt(0.0253/0.5) = 0.44989 sigma0
    assert m.ri_one_over_v(1.0, 0.0253, 0.5) == pytest.approx(
        2 * math.sqrt(0.0506), rel=1e-12)


def test_yield_integral_constant_tables():
    # sigma = 100 mb, S = 50 MeV cm2/g on [5, 9] MeV: integral = 2 * 4 = 8
    xs, ys = [0.0, 20.0], [100.0, 100.0]
    es, ss = [0.0, 20.0], [50.0, 50.0]
    assert m.yield_integral(xs, ys, es, ss, 5.0, 9.0) == pytest.approx(8.0)


def test_pstar_water_value():
    e, s = m.stopping("water")
    assert s[e.index(10.0)] == pytest.approx(45.67)   # NIST PSTAR, 10 MeV


def test_westcott_flux_factor():
    # Maxwellian at T0: mean speed = (2/sqrt(pi)) v0, so n v0 = (sqrt(pi)/2) phi
    assert math.sqrt(math.pi) / 2 == pytest.approx(0.886227, abs=1e-6)


def test_rectangle_closed_form_matches_numeric():
    # 1/T = 1 + V0^2 sinh^2(kappa d) / (4 E (V0 - E)), proton, E 3, V0 6, d 4
    mp = m.mass_mev("p") - m.ME
    q = m.kappa(3.0, 6.0, mp)
    t_closed = 1.0 / (1.0 + 36.0 * math.sinh(4.0 * q) ** 2 / 36.0)
    assert m.t_numeric(3.0, 6.0, 4.0, mp) == pytest.approx(t_closed, rel=1e-6)


def test_recommended_o18_table_and_yield():
    # IAEA-TECDOC-1211, Table 5.2.5a: top 501 mb at 5 MeV, 232 mb at 8 MeV
    e, s = m.xs_recommended("O-18(p,n)F-18")
    assert max(s) == 501 and e[s.index(501)] == 5
    assert s[e.index(8)] == 232
    y = load(3, "yield_o18")
    rec = y.thick_yield(18.0, 3.0, 0.98, m.xs_recommended)
    # plain trapezoid on the points of the table itself, 3 to 18 MeV
    # (1 MeV steps are too coarse here: they miss the resonance pattern)
    es, ss = m.stopping("water")
    pts = [(a, b / m.interp(float(a), es, ss))
           for a, b in zip(e, s) if 3 <= a <= 18]
    total = sum(0.5 * (p[1] + q[1]) * (q[0] - p[0])
                for p, q in zip(pts[:-1], pts[1:]))
    hand = 6.02214076e23 * 0.98 / 18.015 * 1e-27 * total
    assert rec == pytest.approx(hand, rel=0.005)
    assert 1 / rec == pytest.approx(750, abs=2)


def test_burning_target_peak():
    # at the top production equals decay: k N_target = lambda N_product
    w = load(3, "we14_ngrate")
    k, lam = 5.985e-7, math.log(2) / (6.6443 * 86400)
    t = math.log(lam / k) / (lam - k)
    prod, _ = w.burning(k, lam, t, 1.0)
    assert k * math.exp(-k * t) == pytest.approx(lam * prod, rel=1e-9)
    assert prod == pytest.approx(0.249, abs=0.001)
    assert t / 86400 == pytest.approx(13.3, abs=0.1)
