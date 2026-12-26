"""Chapter 7 lessons h: hand-checked tests of lib_h (pure functions)."""
import math

import pytest

from homayoun.chapters import load

h = load(7, "lib_h")


def test_critical_sizes_by_hand():
    # B^2 = 1e-4 -> B = 0.01: slab and sphere pi/B = 314.16, cylinder 240.48
    s = h.critical_sizes(1e-4)
    assert s["slab"] == pytest.approx(314.159265, rel=1e-8)
    assert s["sphere"] == pytest.approx(s["slab"])
    assert s["cylinder"] == pytest.approx(240.4825558, rel=1e-8)
    assert s["cube"] == pytest.approx(math.sqrt(3) * 314.159265, rel=1e-8)
    # least volume: (pi/H)^2 = B^2/3 and (j/R)^2 = 2B^2/3
    assert (math.pi / s["fcyl_H"]) ** 2 == pytest.approx(1e-4 / 3)
    assert (h.J0_ZERO / s["fcyl_R"]) ** 2 == pytest.approx(2e-4 / 3)
    assert s["fcyl_H"] / s["fcyl_R"] == pytest.approx(1.8475, abs=1e-4)


def test_volume_constants_and_minimum():
    c = h.volume_constants()
    assert c["sphere"] == pytest.approx(129.88, abs=0.01)
    assert c["cube"] == pytest.approx(161.11, abs=0.01)
    assert c["fcyl"] == pytest.approx(148.29, abs=0.01)
    v = h.volumes(1.0)
    assert v["fcyl"] == pytest.approx(c["fcyl"])
    # the cylinder volume has its minimum at x = B^2/3
    xs = [0.2, 0.3, 1 / 3, 0.36, 0.5]
    vals = [h.cyl_volume_of_x(x) for x in xs]
    assert min(vals) == pytest.approx(h.cyl_volume_of_x(1 / 3))
    assert h.cyl_volume_of_x(1 / 3) == pytest.approx(c["fcyl"])
    assert h.surface_ratio_cube_sphere() == pytest.approx(1.2407, abs=1e-4)


def test_mean_values_closed_form():
    assert h.mean_cos_slab() == pytest.approx(0.63662, abs=1e-5)
    # 2 J1(2.4048)/2.4048 with J1(2.4048) = 0.51915
    assert h.mean_j0_disc() == pytest.approx(2 * 0.519147 / 2.404826, rel=1e-5)
    assert h.mean_sinc_sphere() == pytest.approx(0.303964, abs=1e-6)
    qr, qa, qt = h.fcyl_peak_to_average(22.72, 60.0, 0.0)
    assert qt == pytest.approx(3.6382, abs=1e-4)
    # axial with 8 cm: y = 60 pi / (2 x 76) = 1.24005, y / sin y
    qr, qa, qt = h.fcyl_peak_to_average(22.72, 60.0, 8.0)
    y = 60 * math.pi / 152
    assert qa == pytest.approx(y / math.sin(y))
    assert qt == pytest.approx(2.0066, abs=1e-4)


def test_two_group_collapse_by_hand():
    # EIR fresh LEU cell (TECDOC-233 F-3): hand values of the lesson
    c = h.collapse_two_group(1.448, 0.3069, 6.935e-3, 0.1241, 6.448e-3,
                             0.2287, 2.374e-2)
    assert c["L1"] == pytest.approx(1.448 / 0.030675, rel=1e-9)
    assert c["L1"] == pytest.approx(47.205, abs=1e-3)
    assert c["L2"] == pytest.approx(2.4730, abs=1e-4)
    assert c["M2"] == pytest.approx(49.678, abs=1e-3)
    assert c["kinf"] == pytest.approx(0.050198 / 0.030675, rel=1e-4)
    assert h.k_bare(1.635652, c["M2"], 1.3945e-2) == pytest.approx(0.9663, abs=1e-4)
    # two-group generation count with B^2 = 0: equals k_inf of the cell
    args = (1.448, 0.3069, 6.935e-3, 0.1241, 6.448e-3, 0.2287, 2.374e-2)
    assert h.k_two_group(*args, 0.0) == pytest.approx(c["kinf"])
    # with the 8 cm buckling, by hand: 0.15344 + 0.56493 x 1.80783
    assert h.k_two_group(*args, 7.8367e-3) == pytest.approx(1.17476, abs=2e-5)


def test_core_split_balance():
    """lesson_h_split: the bare core with and without the extrapolation
    distance, and the direction of the two net currents."""
    s = load(7, "lesson_h_split")
    on_face, outside = s.bare(0.0), s.bare(3.1)
    assert on_face["k"] < 1 < outside["k"]
    # by hand: B2 = (2.405/22.72)^2 + (pi/60)^2 = 0.013945; M2 = 49.7
    assert on_face["b2"] == pytest.approx(0.013945, rel=1e-3)
    assert on_face["leak"] == pytest.approx(0.693 / 1.693, rel=2e-3)
    water = s.reflected(0.0)
    assert water["fast"] > 0 > water["thermal"]
    # outward crossings exceed the net number
    assert water["fast out"] + water["thermal out"] \
        > water["fast"] + water["thermal"]
