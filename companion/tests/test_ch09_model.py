"""Chapter 9 model: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(9, "model")


def test_composition_by_hand():
    # 1 g U-235 per cm3 of meat, enrichment 1, U weight fraction 0.5:
    d = m.meat_densities(235.0, 1.0, 0.5, 235.0, 235.0, 238.0, 27.0)
    assert d["N5"] == pytest.approx(m.NA24 / 235.0)
    assert d["N8"] == pytest.approx(0.0)
    assert d["NAl"] == pytest.approx(m.NA24 / 27.0)       # 1 g Al per cm3
    assert d["rho_U"] == pytest.approx(1.0)
    assert m.enrichment_wt(1.0, 1.0, 235.0, 235.0) == pytest.approx(0.5)


def test_thermal_factors():
    assert m.maxwell_1v_factor(293.6) == pytest.approx(math.sqrt(math.pi) / 2)
    assert m.eta_mix(2.4, 1.0, 500.0, 600.0, 0.0, 2.7) == pytest.approx(2.0)
    assert m.f_flat(3.0, [1.0]) == pytest.approx(0.75)
    # ratio N8/N5 for 50 wt% with equal masses is 1
    assert m.ratio_n8_n5(0.5, 1.0, 1.0) == pytest.approx(1.0)


def test_disadvantage_limits():
    # weak absorbers: F -> 1 + (ka)^2/3, E -> 1, zeta -> 1
    d = m.disadvantage_slab(0.01, 1e-4, 1.0, 0.01, 1e-4, 1.0)
    assert d["F"] == pytest.approx(1.0, abs=1e-6)
    assert d["zeta"] == pytest.approx(1.0, abs=1e-6)
    x = 0.5
    assert m.disadvantage_slab(x, 1.0, 1.0, 1.0, 1e-8, 1.0)["F"] == pytest.approx(
        x / math.tanh(x))


def test_escape_and_dancoff():
    assert float(m.p_escape_slab(1e-6)) == pytest.approx(1.0, abs=1e-4)
    assert float(m.p_escape_slab(50.0)) == pytest.approx(1 / 100.0, rel=1e-6)
    assert m.dancoff_slab(0.0) == pytest.approx(1.0)
    assert m.dancoff_slab(30.0) == pytest.approx(0.0, abs=1e-12)
    # Wigner-Bell with a = 1: (1 - C)/lbar
    assert m.sigma_escape(0.1, 0.5, 1.0) == pytest.approx(5.0)


def test_cp_conservation_and_reciprocity():
    tau = np.array([0.05, 0.1, 0.4, 0.2])
    P = m.slab_cp_matrix(tau, 400)
    assert P.sum(axis=1) == pytest.approx(np.ones(4), abs=1e-8)
    for i in range(4):
        for j in range(4):
            assert tau[j] * P[j, i] == pytest.approx(tau[i] * P[i, j], rel=1e-9)


def test_cp_homogeneous_flat():
    # identical regions with a uniform source -> flat flux q / Sigma_a
    w = [0.1, 0.2, 0.3]
    x, phi, reg, ws, _ = m.slab_cp_flux(w, [1.0] * 3, [0.8] * 3, [2.0] * 3, [3, 3, 3])
    assert phi == pytest.approx(np.full(9, 2.0 / 0.2), rel=1e-8)


def test_fd_homogeneous_flat():
    x, phi, reg, h = m.slab_diffusion_fd([0.1, 0.2], [0.5, 0.5], [0.1, 0.1],
                                         [1.0, 1.0], [5, 5])
    assert phi == pytest.approx(np.full(10, 10.0))


def test_line_shape():
    x = m.x_grid(2000, 2000.0)
    assert np.trapezoid(m.psi(x, 1e9), x) == pytest.approx(math.pi, rel=2e-3)
    assert np.trapezoid(m.psi(x, 0.5), x) == pytest.approx(math.pi, rel=2e-3)
    assert float(m.psi(0.0, 1e9)) == pytest.approx(1.0)


def test_dilute_single_resonance():
    # dilute limit: I = pi sigma0 Gamma_g / (2 E0)
    tab = [(10.0, 1000.0, 0.1, 0.05, 1e9)]
    i = m.i_res_homogeneous(tab, 1e12, 10.0, 400, 60.0)
    assert i == pytest.approx(math.pi * 1000 * 0.05 / 20.0, rel=1e-4)
    # an almost-empty slab lattice behaves as infinitely dilute
    j = m.i_res_slab_exact(tab, 1e-12, 1.0, 10.0, 0.05, 0.3, 400, 60.0)
    assert j == pytest.approx(i, rel=1e-3)


def test_one_over_v_tail():
    assert m.i_one_over_v(1.0, 0.0253) == pytest.approx(2.0)


def test_xi_values():
    assert m.xi(1.0) == pytest.approx(1.0)
    assert m.xi(12.0) == pytest.approx(0.158, abs=1e-3)
    assert m.xi(16.0) == pytest.approx(0.120, abs=1e-3)


def test_two_group_and_helpers():
    g = [1.4, 0.3, 0.007, 0.12, 0.006, 0.23, 0.024]
    d = m.k_two_group_bare(g, 0.0)
    assert d["k"] == pytest.approx(d["kinf"])
    assert d["P_FNL"] == pytest.approx(1.0) and d["P_TNL"] == pytest.approx(1.0)
    assert m.homogenize([1.0, 3.0], [1.0, 1.0], [1.0, 1.0]) == pytest.approx(2.0)
    assert m.rho_from_k(1.0) == pytest.approx(0.0)
    assert m.linear_fit([0, 1], [1, 3]) == pytest.approx((2.0, 1.0))


def test_tally_is_the_six_factor_formula():
    s = load(9, "story")
    rows = s.tally(2.0, 0.8, 0.9, 1.01, 0.7, 0.95)
    assert [round(x[1], 3) for x in rows[:3]] == [1000.0, 1010.0, 707.0]
    assert rows[-1][1] == pytest.approx(1000 * 2.0 * 0.8 * 0.9 * 1.01 * 0.7 * 0.95)


def test_flux_dip_is_a_ratio_and_grows_with_uranium_238():
    s = load(9, "story")
    _, sd, top = s.dip()
    assert all(0.0 < t < 1.0 for t in top)
    # less scatterer per U-238 atom means a deeper dip: plates < mixture < HEU
    assert sd[1] < sd[0] < sd[2] and top[1] < top[0] < top[2]


def test_flux_average_and_hard_spectrum_limit():
    # a constant is its own average; the weight matters only for a slope
    de, phi = np.array([1.0, 3.0]), np.array([2.0, 1.0])
    assert m.flux_average(de, phi, np.array([7.0, 7.0])) == pytest.approx(7.0)
    assert m.flux_average(de, phi, np.array([0.0, 1.0])) == pytest.approx(3.0 / 5.0)


def test_weakly_absorbing_spectrum_is_nearly_maxwellian():
    # Little absorption: the neutrons settle near the Maxwellian, whose 1/v
    # factor at 293.6 K is sqrt(pi)/2. More absorption hardens the spectrum, so
    # the factor falls. (The mesh loses its own neutron balance below about
    # 1e-3 1/cm; the chapter uses 0.02 1/cm and more.)
    inv_v = lambda e: np.sqrt(0.0253 / e)
    av = []
    for s in (1e-3, 1e-2, 1e-1):
        e, de, phi = m.free_gas_spectrum(0.0253, 20.4, 0.0667, lambda x, s=s: s * inv_v(x),
                                         0.625, 240, 1e-4)
        assert np.all(phi > 0)
        av.append(m.flux_average(de, phi, inv_v(e)))
    assert av[0] == pytest.approx(math.sqrt(math.pi) / 2, rel=0.005)
    assert av[0] > av[1] > av[2]


def test_one_spectrum_for_water_and_uranium():
    # The mistake of round one: the water and the uranium cross sections must
    # fall from their 2200 m/s values by nearly the same factor.
    ts = load(9, "thermal_spectrum")
    q, thick, f = ts.solve()
    (a5, _, sw, _), f0 = f["all at 2200 m/s"][:2]
    (b5, _, tw, _), f1 = f["lattice spectrum (ours)"][:2]
    assert (b5 / a5) / (tw / sw) == pytest.approx(1.0, abs=0.05)
    assert f1 == pytest.approx(f0, abs=0.005)
    assert f["MIXED: lattice U, reflector water"][1] < f1 - 0.03
    assert sw * thick["inv_v"] == pytest.approx(0.0190, rel=0.02)     # ANL, reflector water


def test_every_neutron_of_the_balances_is_counted():
    ms = load(9, "missing")
    for s in (1.0, 0.9):
        row = dict(ms.core_count(s))
        lost = (row["leak fast"] + row["absorbed above 0.625 eV"] + row["leak thermal"]
                + row["absorbed thermal"])
        assert lost == pytest.approx(1000.0)
    b = load(9, "montecarlo").balance(load(9, "montecarlo").cell_leu())
    total = sum(b[x] for x in ("fast", "epi_u5", "epi_u8", "epi_other", "th_u", "th_other"))
    assert total - b["n2n"] == pytest.approx(1.0, abs=5e-4)


def test_control_element_zones_conserve_neutrons():
    z = load(9, "we12_control").zones(n=1000)
    assert 1.0 < z["ratio"] < 2.0 and 0.8 < z["f"] < 0.9
    assert z["k"] < z["k_std"]
