"""Chapter 11 model: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(11, "model")


def bare(a=50.0, n=200, D=1.0, sa=0.02, nsf=0.03):
    mat = m.one_group("f", D, sa, nsf)
    return mat, m.slab_mesh([(a, n, mat)])


def test_bare_slab_k_matches_cosine():
    mat, mesh = bare()
    s = m.solve(mesh)
    # analytic k = nsf / (sa + D (pi/a)^2) = 0.03 / (0.02 + 0.0039478) = 1.2527
    assert m.bare_slab_k(mat, 50.0) == pytest.approx(0.03 / (0.02 + (math.pi / 50) ** 2))
    assert s["k"] == pytest.approx(m.bare_slab_k(mat, 50.0), rel=2e-4)


def test_one_group_operator_is_symmetric_and_self_adjoint():
    _, mesh = bare()
    s = m.solve(mesh)
    assert abs(s["A"] - s["A"].T).max() == 0.0
    assert np.allclose(s["phi"], s["phia"], atol=1e-8)
    assert s["k"] == pytest.approx(s["ka"], rel=1e-10)


def test_two_group_bare_slab_and_adjoint_eigenvalue():
    mat = m.two_group("f", 1.4, 0.3, 0.007, 0.12, 0.024, 0.006, 0.22)
    mesh = m.slab_mesh([(60.0, 240, mat)])
    s = m.solve(mesh)
    assert s["k"] == pytest.approx(m.bare_slab_k2(mat, 60.0), rel=5e-4)
    assert s["ka"] == pytest.approx(s["k"], rel=1e-9)
    # kinf by hand: (0.006 + 0.22*0.024/0.12)/(0.007+0.024) = 0.05/0.031
    assert m.kinf_two_group(mat) == pytest.approx(0.05 / 0.031)


def test_exact_formula_and_first_order():
    mat, mesh = bare()
    s = m.solve(mesh)
    mats = [mat, m.add_absorption(mat, (0.01,), "a")]
    im = mesh.imat.copy()
    im[0, 95:105] = 1
    p = m.perturb(s, mesh.with_mats(imat=im, mats=mats))
    assert p["formula"] == pytest.approx(p["exact"], rel=1e-7)
    assert p["first"] == pytest.approx(p["exact"], rel=0.10)
    # first order by hand: -dSa * sum phi^2 dx / (nsf sum phi^2 dx) over the layer
    phi = s["phi"]
    hand = -0.01 * (phi[95:105] ** 2).sum() / (0.03 * (phi ** 2).sum())
    assert p["first"] == pytest.approx(hand, rel=1e-9)


def test_point_worth_cosine_law():
    mat = m.one_group("f", 1.0, 0.02, 0.03)
    # centre vs a quarter: cos^2(pi/4) = 0.5
    c = m.bare_slab_point_worth(mat, 50.0, 0.0, 0.01)
    q = m.bare_slab_point_worth(mat, 50.0, 12.5, 0.01)
    assert q / c == pytest.approx(0.5)
    assert c == pytest.approx(-0.01 / (0.03 * 25.0))


def test_collapse_keeps_kinf_and_migration_area():
    mat = m.two_group("f", 1.4, 0.3, 0.007, 0.12, 0.024, 0.006, 0.22)
    one = m.collapse_one_group(mat)
    assert one.nsf[0] / one.sa[0] == pytest.approx(m.kinf_two_group(mat))
    assert one.D[0] / one.sa[0] == pytest.approx(1.4 / 0.031 + 0.3 / 0.12)


def test_axial_and_rod_laws():
    # no extrapolation: int cos^2 over [-H/2, H/2] = H/2
    assert m.axial_factor(60.0, 0.0) == pytest.approx(1 / 30.0)
    assert m.axial_mean(60.0, 0.0) == pytest.approx(2 / math.pi)
    assert m.rod_integral_fraction(0, 76) == 0
    assert m.rod_integral_fraction(38, 76) == pytest.approx(0.5)
    assert m.rod_integral_fraction(76, 76) == pytest.approx(1.0)
    assert m.rod_differential_fraction(38, 76) == pytest.approx(2 / 76)


def test_units_and_statistics():
    assert m.rho(1.0) == 0.0
    assert m.pcm(1e-5) == pytest.approx(1.0)
    assert m.dollars(0.007275, 0.007275) == pytest.approx(1.0)
    d, s = m.drho_from_k(1.0, 0.001, 1.0, 0.001)
    assert d == 0.0 and s == pytest.approx(math.sqrt(2) * 0.001)
    # resolving 10 pcm at 3 sigma with sigma 100 pcm at 1e5 histories:
    # sigma needed = 10/(3 sqrt 2) pcm -> N = 1e5 (100/2.357)^2 = 1.8e8
    assert m.histories_needed(1e-3, 1e5, 1e-4, 3.0) == pytest.approx(1.8e8)


def test_density_scaling():
    mat = m.two_group("w", 1.2, 0.16, 5e-4, 0.018, 0.05)
    h = m.scale_density(mat, 0.5)
    assert h.D == (2.4, 0.32)
    assert h.sa[1] == pytest.approx(0.009)
    assert h.s[0][1] == pytest.approx(0.025)


# ---- v4 lesson helpers (hand-checked) ----

def test_thin_sheet_root_and_first_order_limit():
    lt = load(11, "l_thin")
    mat = m.one_group("f", 1.269, 0.02534, 0.03703)
    # fixed point: X = pi - arctan(c X); weak sheet -> X -> pi/2
    xs = lt.root(1.269, 50.0, 1e-6)
    assert xs[-1] == pytest.approx(math.pi / 2, abs=1e-5)
    ex, fo, B, k = lt.worth(mat, 50.0, 2.5e-4)
    # first order by hand: -2 s / (a nSf)
    assert fo == pytest.approx(-2 * 2.5e-4 / (50 * 0.03703))
    assert ex == pytest.approx(fo, rel=1e-3)


def test_twobox_eigenvectors_by_hand():
    tb = load(11, "l_twobox")
    k, k2, v, u = tb.eigen([[0.9, 0.3], [0.2, 0.3]])
    # trace 1.2, det 0.21: k = 0.6 + sqrt(0.15)
    assert k == pytest.approx(0.6 + math.sqrt(0.15))
    assert v[1] == pytest.approx((k - 0.9) / 0.3)
    assert u[1] == pytest.approx((k - 0.9) / 0.2)
    pop = tb.generations([[0.9, 0.3], [0.2, 0.3]], (0, 1), 2)
    assert list(pop[2]) == pytest.approx([0.36, 0.15])


def test_tilt_mode_coefficient_by_hand():
    lt = load(11, "l_tilt")
    mat = m.one_group("f", 1.269, 0.02534, 0.03703)
    c2 = lt.mode_coeff(mat, 50.0, 0.025, 12.5, 2)
    hand = -2 * 50 * 0.025 * 1.0 * math.sin(math.pi / 4) / (1.269 * math.pi ** 2 * 3)
    assert c2 == pytest.approx(hand)
    # the coefficient grows in proportion to the thickness
    assert lt.mode_coeff(mat, 150.0, 0.025, 37.5, 2) == pytest.approx(3 * c2)


# ---- second review round: core map, site cells, rods, transport files ----

def test_core_map_is_symmetric_about_the_trap():
    c = load(11, "common")
    rows = c.core_map()
    # upper and lower half of the grid are mirror images (rows 1 ... 5)
    assert rows[1:6] == rows[1:6][::-1]
    for row in rows:
        left = [(c.token_width(t), t) for t in row]
        assert left == left[::-1]                        # left and right too
        assert sum(w for w, _ in left) == pytest.approx(6.0)
    r, col = c.find("T")[0]
    a, w = c.span(rows[r], col)
    assert a + w / 2 == pytest.approx(3.0)               # on the axis of the grid
    burnups = [c.token_burnup(t) * c.token_width(t) for row in rows for t in row
               if t not in ("W", "G", "T", "C")]
    n = sum(c.token_width(t) for row in rows for t in row if t not in ("W", "G", "T", "C"))
    assert n == pytest.approx(21.0)                      # 21 standard elements
    # by hand: 8 x 5 + 6 x 25 + 7 x 45 = 505
    assert sum(burnups) == pytest.approx(505.0)


def test_sample_patch_has_a_fixed_size_in_cm():
    c = load(11, "common")
    for n in (6, 12):
        mesh = c.hrr_mesh(n)
        xy = c.lattice_centre(mesh, *c.find("T")[0])
        ii, jj = c.patch_cells(mesh, xy)
        assert len(ii) == len(jj) == n // 3
        # one third of the pitch, 8.1 x 7.7 cm, whatever the mesh
        assert len(ii) * mesh.dx[ii[0]] == pytest.approx(8.1 / 3)
        assert len(jj) * mesh.dy[jj[0]] == pytest.approx(7.7 / 3)


def test_two_cell_absorbers_do_not_add():
    tb = load(11, "l_twobox")
    M = [[0.9, 0.3], [0.2, 0.3]]
    k = tb.eigen(M)[0]
    # both columns halved: every eigenvalue is halved, so drho = -1/k exactly
    half = [[x / 2 for x in row] for row in M]
    assert 1 / k - 1 / tb.eigen(half)[0] == pytest.approx(-1 / k)
    # centre column halved: trace 0.75, det 0.105
    kc = 0.375 + math.sqrt(0.375 ** 2 - 0.105)
    assert tb.eigen([[0.45, 0.3], [0.1, 0.3]])[0] == pytest.approx(kc)


def test_weighted_mean_of_runs():
    lt = load(11, "l_transport")
    # equal errors: plain mean, error / sqrt(2); the spread (0.05) is smaller
    m1, e1 = lt.mean([(1.0, 0.2), (1.1, 0.2)])
    assert m1 == pytest.approx(1.05) and e1 == pytest.approx(0.2 / math.sqrt(2))
    # runs that disagree: half the difference is the error of the mean
    m2, e2 = lt.mean([(0.0, 0.1), (2.0, 0.1)])
    assert m2 == pytest.approx(1.0) and e2 == pytest.approx(1.0)
    # weights 1/e^2 = 4 and 1
    assert lt.mean([(1.0, 0.5), (6.0, 1.0)])[0] == pytest.approx(2.0)


def test_transport_confirms_signs_and_order_of_the_sites():
    """Fresh fuel in both: the stored Monte Carlo runs and the two-group
    model give the same signs for the empty capsule and the same order of the
    Lu target (trap, graphite, water)."""
    lt = load(11, "l_transport")
    two = lt.fresh_worths(lt.fresh_model()[0])
    mc = {nm: dict(zip(("P1", "P4", "P3"), (m for m, _ in v)))
          for nm, *v in lt.table()}
    empty, lu = mc["empty, 10 cm3"], mc["Lu target in 3.5 cm3"]
    for p in ("P1", "P3", "P4"):
        assert (two["empty", p] > 0) == (empty[p] > 0)
    assert empty["P1"] > 0 > empty["P4"] > empty["P3"]
    assert lu["P1"] < lu["P3"] < lu["P4"] < 0
    assert two["Lu", "P1"] < two["Lu", "P3"] < two["Lu", "P4"] < 0


def test_te_resonance_integral_is_the_abundance_weighted_sum():
    from homayoun import data
    t = load(11, "targets")
    d = data.nuclear()["tellurium_jendl40"]
    by_hand = sum(data.abundance(n) * v["I_g"] for n, v in d.items())
    assert t.te_resonance()["I_nat"] == pytest.approx(by_hand)
    assert 0 < t.te_resonance()["share_123"] < 1
