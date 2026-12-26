"""Tests of the Chapter 33 programs added on 2026-12-23: the opening puzzle, the
hand history, two layers, slanting beams, the duct, slow neutrons, drying, the
sphere and the option first_exit of slab_buildup."""
import math

import pytest

from homayoun.chapters import load

# through the loader only: other chapters have programs with the same names, so
# this folder must not stay on sys.path
C = load(33, "common")
W = load(33, "wall_runs")
l_duct, l_history = load(33, "l_duct"), load(33, "l_history")
l_neutron, l_slab = load(33, "l_neutron"), load(33, "l_slab")
m = C.m


@pytest.fixture(scope="module")
def runs():
    return W.load()


def test_puzzle_uncollided_is_the_exponential_law(runs):
    d = runs["puzzle"]["concrete 77 cm"]
    x = float(m.make_medium("concrete").mu(1.0)) * 77.0
    assert d["uncollided"] == pytest.approx(math.exp(-x), rel=1e-6)
    assert 20 < d["number"] / d["uncollided"] < 30


def test_wall_buildup_is_below_infinite_medium(runs):
    for med in ("concrete", "water", "iron", "lead"):
        case = C.load_case(med, 1.0)
        for x in (2, 4, 7, 10):
            assert runs["slab"][f"{med} {x}"]["B"] < float(C.b_at(case, x)) * 1.02


def test_buildup_grows_when_the_last_layer_scatters(runs):
    d = runs["layers"]
    assert d["lead then concrete, point"]["B"] > 1.8 * d["concrete then lead, point"]["B"]
    assert d["lead alone, point"]["B"] < d["concrete then lead, point"]["B"]


def test_published_tables_within_three_percent_with_their_own_concrete(runs):
    pub = m.xs_data()["nureg5740"]["exposure_buildup"]
    for x in (1, 2, 4, 7, 10):
        p = pub["concrete"][1.0][pub["mfp"].index(x)]
        assert runs["nbs"]["NBS concrete, 1 MeV"][f"B{x}"] == pytest.approx(p, rel=0.03)
    for med in ("water", "iron", "lead"):
        for x in (1, 2, 4, 7, 10):
            p = pub[med][1.0][pub["mfp"].index(x)]
            assert float(C.b_at(C.load_case(med, 1.0), x)) == pytest.approx(p, rel=0.03)


def test_hydrogen_alone_does_not_explain_the_concrete_gap(runs):
    a, b = runs["nbs"]["NIST concrete, 1 MeV"], runs["nbs"]["NIST concrete, hydrogen of NBS, 1 MeV"]
    assert a["B7"] == pytest.approx(b["B7"], rel=0.02)


def test_duct_hand_values_and_missing_reflections():
    d = l_duct.duct()
    assert d["hand_end"] == pytest.approx((500 / 300) ** 2 * d["a_end"] * 900 / 160000, rel=1e-9)
    hand = d["hand_end"] + d["hand_face"] + d["hand_floor"]
    assert 2.0 < d["mc"] / hand < 2.3
    # exactly one collision: the direct integral against the transport tally
    assert d["first"] == pytest.approx(sum(d["one"].values()), rel=0.03)


def test_slow_flux_follows_the_fast_flux_in_the_wet_concrete():
    s, rows = l_neutron.plane_profile()
    assert s["kappa"] > s["sig_r"]
    assert s["sig_a"] == pytest.approx(0.0135, abs=2e-4)
    assert s["D"] == pytest.approx(0.300, abs=0.003)
    assert rows[-1][3] == pytest.approx(s["limit"], rel=0.01)
    assert s["limit"] == pytest.approx(11.1, abs=0.1)


def test_a_drying_wall_loses_density_too():
    lost, rho, sig, ratio = l_neutron.drying()
    assert lost == pytest.approx(0.368, abs=0.002)
    assert rho == pytest.approx(2.3 - lost)
    assert sig == pytest.approx(0.0718, abs=2e-4)
    assert 40 < ratio < 48


def test_infinite_medium_table_is_low_for_a_very_slanting_beam():
    got = {(med, deg): inf / b for med, deg, _, b, _, inf in l_slab.slanting()}
    assert got["concrete", 45] > 1.2
    assert got["concrete", 60] < 0.8 and got["lead", 60] < 0.8


def test_sphere_closed_form_against_a_direct_sum_of_strings():
    for y in (0.1, 0.958, 5.0):
        n = 4000
        total = 0.0
        for i in range(n):
            q = (i + 0.5) / n
            total += (1 - math.exp(-2 * y * math.sqrt(1 - q * q))) / y * 2 * math.pi * q / n
        assert m.sphere_far_fraction(y) == pytest.approx(total / (4 / 3 * math.pi), rel=1e-4)
    assert m.sphere_far_fraction(200.0) == pytest.approx(3 / 800, rel=1e-3)


def test_ten_line_program_gives_the_scattered_share(runs):
    x = float(m.make_medium("concrete").mu(1.0))
    share = l_history.follow_many(4 / x, 4000)
    d = runs["slab"]["concrete 4"]
    # "number" in the cache is the collided photons only
    assert share == pytest.approx(d["number"], abs=0.02)


def test_slab_counts_first_exit():
    """Marking every crossing removes the photons that had already left the thin
    slab; the thickest plane does not change."""
    med = m.make_medium("concrete")
    a = m.slab_buildup(med, 1.0, [1.0, 4.0], 60000, seed=5, first_exit=False)
    b = m.slab_buildup(med, 1.0, [1.0, 4.0], 60000, seed=5)
    assert b["B"][0] < a["B"][0] < b["B"][0] * 1.03
    assert b["B"][1] == pytest.approx(a["B"][1], rel=1e-9)
