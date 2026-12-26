"""Chapter 6 model: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(6, "model")


def test_density_and_sigma():
    # 1 g/cm3 of a substance with M = N_A g/mol has 1 atom per cm3
    assert m.number_density(1.0, m.NA) == pytest.approx(1.0)
    # N = 1e24, sigma = 1 b -> Sigma = 1 /cm, lambda = 1 cm, e^-1 through 1 cm
    assert m.macro(1e24, 1.0) == pytest.approx(1.0)
    assert m.mean_free_path(2.0) == pytest.approx(0.5)
    assert m.uncollided(1.0, 1.0) == pytest.approx(math.exp(-1))
    # 20 wt% U-235: molar mass between the two isotopes
    mu = m.enriched_u_molar(0.2, 235.0, 238.0)
    assert 235.0 < mu < 238.0
    assert 1 / mu == pytest.approx(0.2 / 235 + 0.8 / 238)


def test_speed_energy():
    # 0.0253 eV is the 2200 m/s neutron (to 0.1 %)
    assert m.speed(0.0253) == pytest.approx(2200.0, rel=1e-3)
    assert m.energy(m.speed(1.0)) == pytest.approx(1.0)
    assert m.kt(293.6) == pytest.approx(0.0253, rel=1e-3)


def test_kinematics_by_hand():
    assert m.alpha(1.0) == 0.0
    assert m.xi(1.0) == 1.0
    # A = 12: alpha = (11/13)^2; xi from the formula
    al = (11 / 13) ** 2
    assert m.alpha(12) == pytest.approx(al)
    assert m.xi(12) == pytest.approx(1 + al * math.log(al) / (1 - al))
    assert m.xi(12) == pytest.approx(0.1578, abs=2e-4)
    # xi -> 2/(A+2/3) for heavy nuclei
    assert m.xi(238) == pytest.approx(m.xi_approx(238), rel=1e-3)
    assert m.mu_bar_lab(1.0) == pytest.approx(2 / 3)
    assert m.collisions(math.e ** 2, 1.0, 1.0) == pytest.approx(2.0)
    assert m.xi_mixture([(1.0, 1.0), (0.0, 1.0)]) == pytest.approx(0.5)
    e = m.scatter_energy(np.array([1.0, 1.0]), 12.0, np.array([1.0, -1.0]))
    assert e[0] == pytest.approx(1.0) and e[1] == pytest.approx(al)


def test_mc_slowing_matches_xi():
    r = m.slowing_down_mc([12.0], [1.0], 1.0e6, 1.0, 4000, 1)
    assert r["xi_mc"] == pytest.approx(m.xi(12.0), rel=0.02)


def test_breit_wigner_peak_and_area():
    # sigma0 = 4 pi/k^2 g Gn/G; capture area = (pi/2) sigma0 Gg (Gn const)
    e0, gn, gg, awr = 10.0, 0.001, 0.02, 200.0
    s0 = m.peak_sigma0(e0, gn, gn + gg, 1.0, awr)
    assert s0 == pytest.approx(4 * m.pi_over_k2(e0, awr) * gn / (gn + gg))
    e = np.linspace(e0 - 5, e0 + 5, 200001)
    cap = m.doppler_capture(e, [[e0, 0.5, gn, gg]], awr, 0.0, 0.0)
    assert cap.max() == pytest.approx(s0 * gg / (gn + gg), rel=1e-3)
    area = m.trapz(cap, e)
    assert area == pytest.approx(math.pi / 2 * s0 * gg, rel=0.01)


def test_psi_limits():
    # large zeta -> natural line 1/(1+x^2); area of psi over x is pi for any zeta
    x = np.array([0.0, 1.0, 3.0])
    psi, chi = m.psi_chi(x, 200.0)
    assert psi == pytest.approx(1 / (1 + x ** 2), rel=1e-3)
    assert chi == pytest.approx(x / (1 + x ** 2), rel=1e-3)
    xx = np.linspace(-4000, 4000, 400001)
    for zeta in (0.3, 2.0):
        p, _ = m.psi_chi(xx, zeta)
        assert m.trapz(p, xx) == pytest.approx(math.pi, rel=2e-3)


def test_one_over_v_g_and_maxwell_average():
    # a pure 1/v absorber has g = 1 at any temperature
    e = np.logspace(-6, 0, 20000)
    sig = 10.0 * np.sqrt(m.E0 / e)
    for t in (293.6, 600.0):
        assert m.westcott_g(e, sig, t, 10.0) == pytest.approx(1.0, rel=2e-3)
    assert m.maxwell_avg_1v(1.0, 293.6) == pytest.approx(math.sqrt(math.pi) / 2)
    assert m.maxwell_avg_1v(1.0, 4 * 293.6) == pytest.approx(math.sqrt(math.pi) / 4)


def test_spectra_normalisation():
    e = np.logspace(-5, 1, 40000)
    assert m.trapz(m.maxwell_energy_pdf(e, 300.0), e) == pytest.approx(1.0, rel=1e-3)
    assert m.trapz(m.maxwell_flux_pdf(e, 300.0), e) == pytest.approx(1.0, rel=1e-3)
    em = np.linspace(1e-6, 40, 400001)
    assert m.trapz(m.watt(em, 0.988, 2.249), em) == pytest.approx(1.0, rel=1e-4)
    w = m.watt(em, 0.988, 2.249)
    assert m.trapz(em * w, em) == pytest.approx(m.watt_mean(0.988, 2.249), rel=1e-4)
    # lin-lin helpers on a triangle 0..2 peaking at 1
    ee, cc = np.array([0.0, 1.0, 2.0]), np.array([0.0, 1.0, 0.0])
    assert m.tab_mean(ee, cc) == pytest.approx(1.0)
    assert m.tab_fraction_above(ee, cc, 1.0) == pytest.approx(0.5)
    assert m.tab_median(ee, cc) == pytest.approx(1.0)


def test_hogdahl_and_cd_ratio():
    # sigma0 = 100 b, I0 = 1500 b, phi_th = 1e13, phi_e = 1e12
    assert m.hogdahl_rate(100, 1500, 1e13, 1e12) == pytest.approx(2.5e-9)
    r = m.cd_ratio(100.0, 1500.0, 15.0)
    assert r == pytest.approx(2.0)
    assert m.f_from_cd_ratio(r, 15.0) == pytest.approx(15.0)
    # alpha = 0 leaves I0 unchanged
    assert m.i0_alpha(1500, 100, 5.0, 0.0, 0.5) == pytest.approx(1500)
    assert m.westcott_rate_per_nv0(1.0, 0.0, 5.0) == 1.0


def test_cadmium_helpers():
    # a perfect step filter at 0.5 eV gives back 0.5 eV
    e = np.logspace(-3, 3, 200001)
    t = np.where(e >= 0.5, 1.0, 0.0)
    assert m.equivalent_cutoff(e, t) == pytest.approx(0.5, rel=1e-3)
    # isotropic transmission is below the beam value and 1 at tau = 0
    assert m.transmission_isotropic(0.0) == pytest.approx(1.0)
    assert float(m.transmission_isotropic(1.0)) < math.exp(-1.0)


def test_effective_er_single_level():
    rows = [[5.0, 0.5, 0.01, 0.1]]
    assert m.effective_er(rows, 100.0, 0.0) == pytest.approx(5.0)


def test_v4_energy_and_wavelength():
    # 0.0253 eV: 2200 m/s and lambda = h/p = 0.18 nm; relativistic speed agrees
    assert m.wavelength_nm(0.0253) == pytest.approx(0.1798, rel=1e-3)
    assert m.speed_relativistic(0.0253) == pytest.approx(m.speed(0.0253), rel=1e-9)
    # 2 MeV: non-relativistic speed high by about (3/4) E/mc^2
    x = 2.0e6 / m.MN_EV
    assert m.speed(2.0e6) / m.speed_relativistic(2.0e6) - 1 == pytest.approx(0.75 * x, rel=0.01)
    assert m.inelastic_threshold(1.0, 1.0) == pytest.approx(2.0)


def test_v4_paths_lorentz_lifetime():
    x = m.sample_paths(2.0, 100000, 3)
    assert x.mean() == pytest.approx(0.5, rel=0.02)
    assert m.lorentz(1.0) == pytest.approx(0.5)
    # hbar = 6.582e-16 eV s: a 1 meV level lives 6.58e-13 s
    assert m.lifetime_s(1e-3) == pytest.approx(6.582119569e-13)
    # k^2 is proportional to E
    assert (m.wave_number_fm(4.0, 100) / m.wave_number_fm(1.0, 100)) == pytest.approx(2.0)


def test_v4_kinematics_mc_and_lab_cosine():
    assert m.lab_cosine(1.0, 0.0) == pytest.approx(math.sqrt(0.5))   # 45 degrees
    assert m.lab_cosine(1e6, 0.3) == pytest.approx(0.3, rel=1e-5)    # heavy target
    s = m.scatter_mc(12.0, 100000, 5)
    assert s["mean_ratio"] == pytest.approx((1 + m.alpha(12.0)) / 2, rel=2e-3)
    assert s["mean_mu_lab"] == pytest.approx(2 / 36, abs=0.005)
    assert s["mean_du"] == pytest.approx(m.xi(12.0), rel=0.02)


def test_v4_collision_density_flat():
    edges = np.linspace(0.0, 10.0, 11)
    d = m.collisions_per_lethargy_mc(1.0, 1.0e6, 1.0e6 * math.exp(-10.0), 4000, 2, edges)
    assert d[2:].mean() == pytest.approx(1.0, rel=0.03)


def test_v4_doppler_mc_and_conversions():
    d = m.doppler_mc(6.674, 293.6, 236.0, 100000, 4)
    assert d["sd"] == pytest.approx(d["sd_formula"], rel=0.02)
    assert d["delta"] == pytest.approx(math.sqrt(2) * d["sd_formula"])
    assert m.conventional_from_maxwell(1.0, 293.6) == pytest.approx(math.sqrt(math.pi) / 2)
    assert m.epi_per_lethargy(math.log(10.0), 1.0, 10.0) == pytest.approx(1.0)
    assert m.bound_factor(1.0) == pytest.approx(4.0)
    v = np.linspace(1.0, 20000.0, 200001)
    assert m.trapz(m.maxwell_speed_pdf(v, 300.0), v) == pytest.approx(1.0, rel=1e-4)
    assert m.one_over_e_flux(np.array([2.0]), 4.0, 1.0)[0] == pytest.approx(2.0)


def test_thermal_group_tail():
    # tail weight equals the numeric integral of J(E)/E below the cut
    t = 293.15
    e = np.logspace(-8, math.log10(0.625), 200001)
    num = m.trapz(m.joining(e, t, 5.0) / e, e)
    w = m.tail_lethargy_below(0.625, t, 5.0)
    assert w == pytest.approx(num, rel=1e-4)
    # far above 5 kT the weight is the lethargy width ln(Ec / 5kT)
    assert m.tail_lethargy_below(100.0, t, 5.0) == pytest.approx(
        math.log(100.0 / (5 * m.kt(t))), rel=1e-9)
    # split + given-f inverse are consistent
    sp = m.thermal_group_split(1.0, 0.1, 0.625, t, 5.0)
    f = sp["phi_th"] / 0.1
    assert m.thermal_from_group_given_f(1.0, f, 0.625, t, 5.0) == pytest.approx(sp["phi_th"])
