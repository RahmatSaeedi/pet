"""Chapter 7, lessons e (diffusion equation, plane and point sources,
random walk): hand-checked tests of the kernels and their moments."""
import math

import pytest
from scipy.integrate import quad

from homayoun.chapters import load

m = load(7, "model")


def test_plane_source_by_hand():
    # water, Lamarsh Table 5.2: D 0.16 cm, L 2.85 cm -> phi(0) = L/(2D) = 8.906
    assert m.plane_source_flux(0.0, 1.0, 0.16, 2.85) == pytest.approx(8.90625)
    # one L away the flux is 1/e of its peak
    assert m.plane_source_flux(2.85, 1.0, 0.16, 2.85) == pytest.approx(
        8.90625 / math.e)
    # every neutron is absorbed: integral of Sigma_a phi = 1 (Sigma_a = D/L^2)
    sa = 0.16 / 2.85 ** 2
    tot = quad(lambda x: sa * m.plane_source_flux(x, 1.0, 0.16, 2.85),
               0.0, 200.0)[0]
    assert 2 * tot == pytest.approx(1.0, rel=1e-9)


def test_point_source_moments_by_hand():
    ell = 2.0
    p = lambda r: r * math.exp(-r / ell) / ell ** 2   # noqa: E731
    assert quad(p, 0, 200)[0] == pytest.approx(1.0)
    assert quad(lambda r: r * r * p(r), 0, 200)[0] == pytest.approx(6 * ell ** 2)
    # 4 pi r^2 Sigma_a phi(r) is exactly p(r) for S0 = 1 (D = 1, Sa = 1/L^2)
    r = 3.0
    lhs = 4 * math.pi * r * r * (1 / ell ** 2) * float(
        m.point_source_flux(r, 1.0, 1.0, ell))
    assert lhs == pytest.approx(p(r))
    # fraction beyond one L: 2/e
    assert m.absorbed_beyond(ell, ell) == pytest.approx(2 / math.e)


def test_random_walk_identity():
    # L^2 = l_tr l_a / 3 with l_tr = 3D, l_a = 1/Sigma_a; water 48.7 cm2 = 6 L^2
    d, sa = 0.16, 0.0197
    l_tr, l_a = 3 * d, 1 / sa
    assert 2 * l_tr * l_a == pytest.approx(6 * d / sa)
    assert 2 * l_tr * l_a == pytest.approx(48.73, abs=0.01)


def test_density_scaling():
    # L ~ 1/rho: graphite 1.6 -> 1.7 g/cm3
    _, _, ell = m.scale_density(0.84, 2.4e-4, 1.6, 1.7)
    assert ell == pytest.approx(math.sqrt(0.84 / 2.4e-4) * 1.6 / 1.7)
    assert ell == pytest.approx(55.68, abs=0.01)
