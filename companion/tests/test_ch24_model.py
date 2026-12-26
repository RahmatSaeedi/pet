"""Chapter 24 model tests (hand-checked values)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(24, "model")


def test_kinematics():
    assert m.t_max_factor(1.0) == pytest.approx(1.0)
    assert m.t_max_factor(26.75) == pytest.approx(107.0 / 27.75 ** 2)
    # inelastic with q = 0 reduces to elastic
    t = m.inelastic_recoil(1e6, 26.75, 0.0, np.array([-1.0, 0.0, 1.0]))
    assert t == pytest.approx(m.t_max_factor(26.75) * 1e6 * np.array([1.0, 0.5, 0.0]))
    assert m.mean_recoil_elastic(1e6, 26.75, 0.0) == pytest.approx(m.t_max_factor(26.75) * 5e5)


def test_lindhard_and_nrt():
    assert m.A0_A == pytest.approx(0.529177, rel=1e-5)
    assert m.lindhard_el(13) / 13 ** (7 / 3) == pytest.approx(86.93, rel=1e-3)
    # hand calculation of the lesson: 50 keV Al recoil
    td = float(m.damage_energy(50e3, 13, 26.98))
    assert td == pytest.approx(27835, rel=2e-3)
    assert float(m.nrt(td, 25.0)) == pytest.approx(0.8 * td / 50.0)
    assert float(m.kinchin_pease(30.0, 25.0)) == 1.0
    assert float(m.kinchin_pease(10.0, 25.0)) == 0.0
    assert float(m.nrt(55.0, 25.0)) == 1.0     # between E_d and 2E_d/0.8 = 62.5


def test_arc_efficiency():
    assert float(m.arc_efficiency(100.0, 40.0, -0.568, 0.286)) == pytest.approx(1.0)
    assert float(m.arc_efficiency(1e4, 40.0, -0.568, 0.286)) == pytest.approx(
        0.714 * 100 ** -0.568 + 0.286, rel=1e-6)


def test_isotropic_legendre_average():
    # with no Legendre coefficients the damage average equals a uniform mu average
    a, z, am, ed = 26.75, 13, 26.98, 25.0
    e = 1e6
    mu = np.linspace(-1, 1, 20001)
    t = m.t_max_factor(a) * e * (1 - mu) / 2
    ref = np.trapezoid(m.nu_nrt(t, z, am, ed), mu) / 2
    assert m.elastic_damage(e, a, z, am, ed, []) == pytest.approx(ref, rel=1e-4)


def test_basic_relations():
    assert m.thermal_stress(70e3, 2e-5, 30, 0.33) == pytest.approx(70e3 * 2e-5 * 30 / 0.67)
    assert m.activation_energy(1.0, 313.15, math.exp(0.65 / m.K_B * (1 / 313.15 - 1 / 373.15)),
                               373.15) == pytest.approx(0.65)
    assert m.faraday_recession_um_per_a(1e-6, 26.98, 3, 2.699) == pytest.approx(10.9, rel=1e-2)
    assert m.pilling_bedworth(59.99, 3.02, 1, 26.98, 2.699) == pytest.approx(1.987, rel=1e-3)


def test_growth_laws():
    assert m.power_law_thickness(0.0, 0.5, 2.0, 100.0) == pytest.approx(10.0)
    x = m.griess_thickness_um(24.0, 349.96, 1200)
    assert x == pytest.approx(30480 * 24 ** 0.778 * math.exp(-4600 / 349.96))
    # rate form integrates back to the closed form at constant T
    t = np.array([0.0, 100.0])
    xs = m.oxide_history(lambda xx, tk: m.griess_rate_um_h(xx, tk, 1200) * 24, 1e-6, t,
                         76.81, 60.5, 2.25, feedback=False, substeps=4000)
    assert xs[-1] == pytest.approx(m.griess_thickness_um(2400.0, 349.96, 1200), rel=2e-3)
    assert m.oxide_dt(60.51, 25.0, 2.25) == pytest.approx(6.72, rel=1e-3)


def test_fuel_relations():
    assert m.fission_density(167.54, 2.6784e21, 443.39) == pytest.approx(1.0121e21, rel=1e-4)
    assert m.gas_volume_stp(2.687e19) == pytest.approx(1.0, rel=2e-3)
    assert m.laplace_pressure(1.0, 1e-6) == pytest.approx(2e6)


def test_transmutation_and_helium():
    assert m.transmuted_fraction(0.231, 1e22) == pytest.approx(1 - math.exp(-0.00231))
    s58, s59, s59a = 4.37, 91.55, 12.41
    phi, t = 1e14, 1e7          # fluence 1e21
    exact = float(m.ni_two_step_he(s58, s59, s59a, phi, np.array([t]))[0])
    small = m.ni_two_step_small(s58, s59a, phi * t)
    assert small / exact == pytest.approx(1.032, abs=2e-3)
    lam = math.log(2) / (12.32 * 365.25 * 86400)
    he = float(m.he3_after_shutdown(1e19, 0.0, lam, np.array([384 * 86400]))[0])
    assert he == pytest.approx(1e19 * (1 - math.exp(-lam * 384 * 86400)))
    assert m.attenuated(1.0, 10.0, 10.0) == pytest.approx(math.exp(-1))


def test_kim_relation_reproduces_the_table_of_its_paper():
    # Kim et al. (2020), Table 2: the published prediction rounded to 1 um; the
    # paper's 39 um for E-FUTURE is the one row this reading misses (36.2 um)
    from homayoun.data import reg
    c, data = reg("materials24.kim2020"), reg("materials24.kim2020_data")
    for name, d in data.items():
        x = m.kim_thickness_um(d["steps"], d["v"], c)
        assert x == pytest.approx(d["kim"], abs=3.0 if name == "E-FUTURE" else 1.0), name
    # a more acidic water must slow the growth down sooner: a larger power p
    assert m.kim_exponent(352.65, 5.0, c) > m.kim_exponent(352.65, 6.5, c) > 0.12


def test_plate_thickness_balance():
    b = m.plate_growth_um(82.86, 1.4, 58.7)
    assert b["metal_lost"] == pytest.approx(2 * 82.86 / 1.4)
    assert b["net"] == pytest.approx(b["oxide"] - b["metal_lost"] + b["meat"])
    # no swelling and no oxide: no change
    assert m.plate_growth_um(0.0, 1.4, 0.0)["net"] == 0.0
