"""Chapter 21 model: hand-checked tests (pure functions only)."""
import math

import pytest

from homayoun.chapters import load

m = load(21, "model")


def test_hydraulic_diameter_slit_and_pipe():
    ch = m.channel(2.23e-3, 66.5e-3, heated_width=63e-3)
    assert ch["Dh"] == pytest.approx(4 * 2.23 * 66.5 / (2 * (2.23 + 66.5)) * 1e-3)
    assert ch["Dhe"] == pytest.approx(4 * 2.23e-3 * 66.5e-3 / (2 * 63e-3))
    # square channel: D_h equals the side
    assert m.channel(1.0, 1.0)["Dh"] == pytest.approx(1.0)


def test_laminar_nusselt_140_over_17():
    assert m.laminar_nu_numeric(2000) == pytest.approx(140 / 17, rel=1e-6)
    # mean of the Poiseuille profile is 1, peak 1.5
    n = 1000
    mean = sum(m.poiseuille_profile((i + 0.5) / n, 1.0) for i in range(n)) / n
    assert mean == pytest.approx(1.0, rel=1e-5)
    assert m.poiseuille_profile(0.5, 1.0) == pytest.approx(1.5)


def test_colburn_with_0184_gives_0023():
    re, pr = 2.0e4, 4.0
    assert m.nu_colburn_analogy(re, pr, m.f_mcadams(re)) == pytest.approx(
        0.023 * re ** 0.8 * pr ** (1 / 3))


def test_dittus_boelter_by_hand():
    # Re 1e4, Pr 4: 0.023 * 10^3.2 * 4^0.4 = 63.5
    assert m.nu_dittus_boelter(1e4, 4.0) == pytest.approx(63.48, rel=1e-3)


def test_bergles_rohsenow_inverse():
    q = 5.7774e5
    dT = m.bergles_rohsenow_dT(q, 1.7)
    assert m.bergles_rohsenow_q(dT, 1.7) == pytest.approx(q)
    assert dT == pytest.approx(7.910, abs=2e-3)          # Ch 17 WE 17-4 value


def test_davis_anderson_tangency_consistent():
    k, sg, T, rv, hfg = 0.68, 0.056, 388.3, 0.97, 2.2156e6
    q = 5e5
    dT = m.davis_anderson_dT(q, k, sg, T, rv, hfg)
    assert m.davis_anderson_q(dT, k, sg, T, rv, hfg) == pytest.approx(q)
    # at tangency the liquid at y = r* has exactly the nucleus superheat
    r = m.tangency_radius(q, k, sg, T, rv, hfg)
    liquid = dT - q * r / k
    assert liquid == pytest.approx(m.nucleus_superheat(r, sg, T, rv, hfg), rel=1e-9)


def test_cosine_shape_mean_one_and_peak():
    he = m.cosine_he(1.5, 0.6)
    assert m.cosine_peak_over_mean(0.6, he) == pytest.approx(1.5, rel=1e-9)
    n = 2000
    mean = sum(m.flux_shape((i + 0.5) * 0.6 / n, 0.6, he) for i in range(n)) / n
    assert mean == pytest.approx(1.0, rel=1e-6)
    assert m.rise_fraction(0.0, 0.6, he) == pytest.approx(0.0, abs=1e-12)
    assert m.rise_fraction(0.6, 0.6, he) == pytest.approx(1.0)
    assert m.rise_fraction(0.3, 0.6, he) == pytest.approx(0.5)


def test_whittle_forgan_and_ofi_ratio():
    R = m.whittle_forgan_R(4.708e-3, 0.6, 32.5)
    assert R == pytest.approx(1 / (1 + 32.5 * 4.708 / 600))
    assert m.ofi_power_ratio(10.0, 38.0, 112.0, R) == pytest.approx(R * 74.0 / 10.0)


def test_mirshak_by_hand():
    q = m.chf_mirshak(3.0, 50.0, 2.0)
    assert q == pytest.approx(1.51e6 * 1.3594 * 1.457 * 1.38, rel=1e-4)


def test_zuber_constant():
    q = m.chf_zuber(2.2156e6, 946.97, 0.96976, 0.055941)
    assert q / 1e6 == pytest.approx(1.364, abs=2e-3)


def test_combinations_reproduce_pltemp_random_fq():
    # PLTEMP Table V-1 random Fq column: 1.07 1.20 1.03 1.10 -> 1.24
    assert m.combine_statistical([1.07, 1.20, 1.03, 1.10]) == pytest.approx(1.24, abs=5e-3)
    assert m.combine_deterministic([1.05, 1.10]) == pytest.approx(1.155)
    assert m.combine_mixed([1.1], [1.1, 1.1]) == pytest.approx(1.1 * (1 + 0.1 * math.sqrt(2)))


def test_gap_subfactors_pltemp_example():
    g = m.gap_subfactors(0.124, 0.114, 0.25)       # PLTEMP Table V-1 channel spacing
    assert g["F_bulk"] == pytest.approx(1.155, abs=1e-3)
    assert g["F_h"] == pytest.approx(1.03, abs=2e-3)


def test_sudo_kaminaga_q2_is_energy_balance():
    # q*_2 h_fg scale = (A/Ah) cp dT_in G: the flux that brings the flow to saturation
    G, dT, cp, hfg = 3000.0, 70.0, 4236.0, 2.2156e6
    A, Ah = 1.483e-4, 0.126 * 0.6
    lam = m.laplace_length(0.0559, 946.97, 0.96976)
    sk = m.chf_sudo_kaminaga(G, dT, 50.0, cp, lam, 946.97, 0.96976, hfg, A, Ah, 0.0665)
    assert sk["q2"] * hfg * sk["scale"] == pytest.approx(A / Ah * cp * dT * G, rel=1e-9)
    assert sk["region"] == "II' / I"


def test_bisect_root():
    assert m.bisect(lambda x: x * x - 2, 0, 2) == pytest.approx(math.sqrt(2), abs=1e-9)


def test_if97_tsat_against_nist_points():
    # IAPWS-IF97 Region 4: 1 atm -> 99.974 C, 2 bar -> 120.21 C
    from homayoun import data
    n = data.reg("ch21_water.if97_region4_n")
    assert m.t_sat_if97(1.01325, n) == pytest.approx(99.974, abs=2e-3)
    assert m.t_sat_if97(2.0, n) == pytest.approx(120.21, abs=1e-2)
    # exact nucleus superheat is below the linear one (curvature of T_sat(p))
    assert m.nucleus_superheat_exact(1e-6, 0.0559, 1.7, n) < 20.2


def test_nu_rule_continuous_at_breaks():
    nl, pr = 7.97, 3.9
    assert m.nu_rule(2300.0, pr, nl) == pytest.approx(nl)
    assert m.nu_rule(2999.999, pr, nl) == pytest.approx(m.nu_rule(3000.0, pr, nl), rel=1e-5)
    assert m.nu_rule(1e4, pr, nl) == pytest.approx(m.nu_dittus_boelter(1e4, pr))
