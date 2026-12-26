"""Chapter 17 model: hand-checked tests (pure functions only)."""
import math

import numpy as np
import pytest

from homayoun.chapters import load

m = load(17, "model")


def test_sandwich_two_parameters_by_hand():
    # S = (0.9, -0.9), u = (0.5 %, 0.25 %), r = 0.3:
    # var = 0.81 (0.25 + 0.0625 - 2 * 0.3 * 0.125) e-4 = 0.81 * 0.2375e-4
    C = m.cov_from_sd_corr([0.005, 0.0025], [[1, 0.3], [0.3, 1]])
    assert m.sandwich([0.9, -0.9], C) == pytest.approx(0.81 * 0.2375e-4)
    assert m.contributions([0.9, -0.9], C).sum() == pytest.approx(m.sandwich([0.9, -0.9], C))


def test_eigen_2x2_closed_form_and_orthogonality():
    l1, l2, th = m.eig_2x2_sym(4.0, 1.0, 1.0)
    w, Q = m.eig_sym([[4.0, 1.0], [1.0, 1.0]])
    assert (l1, l2) == pytest.approx(tuple(w))
    assert l1 + l2 == pytest.approx(5.0) and l1 * l2 == pytest.approx(3.0)
    assert abs(Q[:, 0] @ Q[:, 1]) < 1e-12


def test_cholesky_2x2():
    L = m.cholesky_2x2(4.0, 2.0, 5.0)        # l11 2, l21 1, l22 2
    assert L.tolist() == [[2.0, 0.0], [1.0, 2.0]]


def test_fixed_source_adjoint_matches_resolve():
    A = np.array([[0.3, -0.2], [-0.2, 0.25]])
    q = np.array([1.0, 0.0])
    cvec = np.array([0.0, 0.01])
    x = np.linalg.solve(A, q)
    y = m.fixed_source_adjoint(A, cvec)
    assert y @ q == pytest.approx(cvec @ x)
    dA = np.array([[0.1, 0.0], [0.0, 0.0]])  # Sigma_a1 relative change
    dR = m.fixed_source_dR(y, x, dA, np.zeros(2))
    eps = 1e-6
    R1 = cvec @ np.linalg.solve(A + eps * dA, q)
    assert dR == pytest.approx((R1 - cvec @ x) / eps, rel=1e-5)


def test_wilks_sizes():
    assert m.wilks_n(0.95, 0.95) == 59
    assert m.wilks_n(0.95, 0.95, 2) == 93
    assert m.wilks_n(0.95, 0.95, 1, two_sided=True) == 93
    assert m.wilks_n(0.95, 0.95, 3) == 124
    assert m.coverage_conf(59, 0.95) == pytest.approx(1 - 0.95 ** 59)
    assert m.wilks_first_order_closed(0.95, 0.95) == pytest.approx(math.log(0.05) / math.log(0.95))


def test_normal_tolerance_factor_nist_example():
    # NIST/SEMATECH e-Handbook 7.2.6.3: N 43, p 0.90, confidence 0.99 -> 1.8740
    assert m.normal_tolerance_k(43, 0.90, 0.99) == pytest.approx(1.8740, abs=5e-4)


def test_lu177_sensitivity_closed_form():
    r, lam, t = 6e-7, 1.2e-6, 6e5
    f = lambda x: m.lu177_per_atom(x, lam, t)
    fd = (f(r * 1.0001) - f(r * 0.9999)) / (0.0002 * f(r))
    assert m.lu177_dlnA_dlnr(r, lam, t) == pytest.approx(fd, rel=1e-6)
    assert m.lu177_dlnA_dlnr(1e-12, lam, t) == pytest.approx(1.0, abs=1e-5)


def test_gls_scalar_reduces_to_weighted_mean():
    # one parameter, S = 1: posterior = inverse-variance weighted mean
    xp, Cp, chi2, K = m.gls_update([0.0], [[4.0]], [[1.0]], [[1.0]], [1.0])
    assert xp[0] == pytest.approx(0.8)
    assert Cp[0, 0] == pytest.approx(0.8)
    assert chi2 == pytest.approx(1.0 / 5.0)


def test_lognormal_mean_one():
    mu, s = m.lognormal_params(1.0, 0.3)
    assert math.exp(mu + s * s / 2) == pytest.approx(1.0)
    assert math.exp(2 * mu + s * s) * (math.exp(s * s) - 1) == pytest.approx(0.09)


def test_bergles_rohsenow_inverse():
    dT = m.bergles_rohsenow_dTsat(5.0e5, 1.7)
    n = 2.16 / 1.7 ** 0.0234
    assert 1082.9 * 1.7 ** 1.156 * (1.8 * dT) ** n == pytest.approx(5.0e5)


def test_three_lab_spread_by_hand():
    # 1, 2, 3: mean 2, s 1, s/mean 0.5, divided by sqrt(3)
    lp = load(17, "lessons_puzzle")
    sp = lp.spread([1.0, 2.0, 3.0])
    assert sp["mean"] == pytest.approx(2.0) and sp["s"] == pytest.approx(1.0)
    assert sp["rel_mean"] == pytest.approx(0.5 / math.sqrt(3))


def test_lu177_capture_by_hand():
    # r t = ln 2, Lambda t = 2 ln 2: r/(Lambda - r) = 1 and
    # e^-rt - e^-Lambda t = 1/2 - 1/4, so 0.25 atoms per initial atom
    t = math.log(2)
    assert m.lu177_per_atom(1.0, 1.5, t, 0.5) == pytest.approx(0.25)
    f = lambda b: m.lu177_per_atom(6e-7, 1.2e-6, 6e5, b)
    b = 1.6e-7
    fd = (f(b * 1.0001) - f(b * 0.9999)) / (0.0002 * f(b))
    assert m.lu177_dlnA_dlnburn(6e-7, 1.2e-6, 6e5, b) == pytest.approx(fd, rel=1e-5)
    assert fd < 0


def test_lutetium_chain_budget_closes():
    # the parts recombine; the activity follows from its own steps; the
    # change of the activity with the flux agrees with a finite step
    lp = load(17, "lessons_puzzle")
    d = lp.chain()
    assert d["uphi"] == pytest.approx(math.sqrt(sum(v * v for v in d["parts"].values())))
    assert d["uA"] == pytest.approx(math.sqrt((d["S"] * d["uphi"]) ** 2
                                              + d["ulu"] ** 2 + d["ucap"] ** 2))
    assert d["S"] == pytest.approx(d["Sw"] + d["Sb"])
    g = lambda e: m.lu177_per_atom(d["w"] * e, d["lam"], d["t"], d["burn"] * e)
    assert d["S"] == pytest.approx((g(1.001) - g(0.999)) / 0.002 / g(1.0), rel=1e-4)
    assert d["A"] < d["Anc"] < d["A0"]
    # 0.815 until 2026-12-11; f in the trap is now 23 (Chapter 6, from the book's
    # Monte Carlo), so the trap-mean flux of Chapter 10's hand-over fell from
    # 1.6289e14 to 1.5887e14 and the program now gives 0.8027 TBq/mg
    assert d["A"] == pytest.approx(0.803, abs=0.001)
    assert d["uA"] == pytest.approx(0.055, abs=0.001)


def test_monte_carlo_register_agrees_with_its_output():
    # data/register.d/ch17.yml against research/ch17-montecarlo/results-table.txt
    from pathlib import Path
    root = Path(__file__).resolve().parents[2]
    rows = {}
    for line in (root / "research/ch17-montecarlo/results-table.txt").read_text(
            encoding="utf-8").splitlines():
        w = line.split()
        if len(w) > 2 and not w[0].startswith("mean"):
            rows[w[0]] = (float(w[1]), float(w[2]))
    v = load(17, "common").R("ch17.trap_monte_carlo")
    for key, row in (("phi2_centre", "centre"), ("phi2_centre_square", "box"),
                     ("phi2_trap_mean", "trap"), ("phi2_fuel_mean", "fuel"),
                     ("centre_over_fuel", "c_f"), ("nv0_over_phi2_thermal", "nvmt"),
                     ("nv0_over_phi2_all", "nvm")):
        assert v[key] == pytest.approx(rows[row][0], rel=1e-3), key
    assert v["phi2_centre_unc"] == pytest.approx(
        rows["centre"][0] * rows["centre"][1] / 100, rel=0.02)


def test_batch_solver_equals_the_slab_solver():
    # three parameter vectors at once against one solution at a time
    li, c = load(17, "lessons_i"), load(17, "common")
    F = np.ones((3, c.NP))
    F[1, 3], F[2, 5], F[2, 6] = 1.05, 0.97, 1.04
    k, rt = li.batch_solve(F)
    for i in range(3):
        sol = c.solve(F[i], adjoint=False)
        assert k[i] == pytest.approx(sol["k"], rel=1e-6)
        assert rt[i] == pytest.approx(c.trap_ratio(sol), rel=1e-6)


def test_hand_cases_of_the_lessons():
    h = load(17, "lessons_hand")
    phi, good, wrong = h.two_cells()
    assert good[0] == pytest.approx(0.01 * phi[1])       # importance = response
    assert wrong[0] == pytest.approx(good[0] / 2)        # without the transpose
    phi, k, ad, den, s_a, s_12 = h.one_cell_k()
    assert k == pytest.approx(1.8)
    assert s_a == pytest.approx(-0.16 / 0.18) and s_12 == pytest.approx(0.016 / 0.18)
    C, L = h.chol3()
    assert L @ L.T == pytest.approx(C)


def test_reactivity_step_of_seven_labs():
    # the levels scatter by > 1000 pcm, the burnup step by < 200 pcm
    q = load(17, "lessons_puzzle").burnup_step()
    assert len(q["rb"]) == 7
    assert np.std(q["rb"], ddof=1) > 1000 > 200 > np.std(q["step"], ddof=1)
    assert q["r"] > 0.99


def test_wilks_fourth_order_needs_153():
    assert m.wilks_n(0.95, 0.95, 4) == 153
    assert m.wilks_n(0.80, 0.95) == 14
