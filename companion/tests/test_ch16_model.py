"""Chapter 16 model tests: hand-checkable properties of the pure helpers."""
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))
from homayoun.chapters import load  # noqa: E402

m = load(16, "model")


def test_endf_float():
    assert abs(m.endf_float(" 2.530000-2") - 0.0253) < 1e-15
    assert abs(m.endf_float(" 1.001000+3") - 1001.0) < 1e-12


def test_loglog_reproduces_one_over_v():
    s = lambda e: 0.3326 * math.sqrt(0.0253 / e)
    x1, x2 = 0.0253, 0.1
    v = m.interp_law(x1, x2, s(x1), s(x2), 0.05, 5)
    assert abs(v - s(0.05)) < 1e-12
    assert abs(m.loglog_slope(x1, x2, s(x1), s(x2)) + 0.5) < 1e-12


def test_park_miller_by_hand():
    assert m.lcg(12345, 1)[0] == 16807 * 12345          # below the modulus
    assert m.lcg(12345, 1000)[-1] == m.lcg_skip(12345, 1000)
    assert m.lcg_period(7, 5, 3, 16) == 16               # Hull-Dobell
    assert m.lcg_period(7, 5, 0, 16) == 4


def test_segment_limits():
    out, avg = m.segment(np.array([0.2]), 0.441, np.array([0.0]))
    assert abs(out[0] - 0.2) < 1e-14 and abs(avg[0] - 0.2) < 1e-14
    out, avg = m.segment(np.array([0.2]), 0.441, np.array([50.0]))
    assert abs(out[0] - 0.441) < 1e-12                   # thick: source level


def test_gauss_half_weights():
    for n in (2, 4, 8):
        mu, w = m.gauss_half(n)
        assert abs(w.sum() - 1.0) < 1e-14
        assert abs(np.dot(w, mu) - 0.5) < 1e-14


def test_one_node_nodal_is_exact():
    D, sa, nsf, a = 1.2690, 0.025345, 0.037028, 50.0
    k_ex = nsf / (sa + D * (math.pi / a) ** 2)
    nd = m.Node(a / 2, np.array([D]), np.array([[sa]]), np.array([[nsf]]))
    assert abs(m.nodal_solve([nd])["k"] - k_ex) < 1e-9


def test_half_node_fd_limit():
    ga, gb = m._gfun(1e-12, 8.0)
    assert abs(ga.real - 0.25) < 1e-9 and abs(gb.real - 0.25) < 1e-9


def test_depletion_orders():
    n0, c, T = 1.0, 0.12, 1.0
    ex = m.depl_exact(n0, c, T)
    eb = [abs(m.depl_bos(n0, c, T, s) - ex) for s in (10, 20)]
    ep = [abs(m.depl_pc(n0, c, T, s) - ex) for s in (10, 20)]
    assert 1.9 < eb[0] / eb[1] < 2.1
    assert 3.8 < ep[0] / ep[1] < 4.2


def test_doppler_keeps_one_over_v():
    assert abs(m.doppler_one_over_v(3.0, 5.0) - 0.6) < 1e-6


def test_mms_second_order():
    a, D, sa = 10.0, 1.0, 0.1
    f = lambda x: (x / a) * (1 - x / a) * np.exp(x / a)
    src = lambda x: D * (x / a) * (x / a + 3) * np.exp(x / a) / a ** 2 + sa * f(x)
    e = []
    for n in (40, 80):
        x, phi = m.fd_dirichlet(a, n, D, sa, src)
        e.append(np.max(np.abs(phi - f(x))))
    assert abs(m.observed_order(e[0], e[1]) - 2.0) < 0.02


def test_entropy_and_ptable():
    x = np.linspace(0.025, 0.975, 40)
    assert abs(m.shannon_entropy(x, 0.0, 1.0, 8) - 3.0) < 1e-12
    st = np.array([1.0, 2.0, 50.0, 300.0, 5.0, 7.0])
    sc = 0.3 * st
    du = np.array([1.0, 2.0, 1.0, 0.5, 1.5, 1.0])
    t = m.probability_table(st, sc, du, 3)
    assert abs(t["p"].sum() - 1.0) < 1e-14
    assert abs(np.dot(t["p"], t["st"]) - np.dot(du, st) / du.sum()) < 1e-12


def test_ce_stats_toy():
    s = m.ce_stats([1.0, 1.002], [1.0, 1.0], [0.001, 0.001], [0.0, 0.0])
    assert abs(s["mean"] - 1.001) < 1e-12
    assert abs(s["wmean"] - 1.001) < 1e-12


def test_group_constants_come_from_one_spectrum():
    """The chapter's puzzle: in one spectrum every 1/v absorber has the same
    ratio of the group constant to its 2200 m/s value. The water constant of a
    thick reflector breaks the rule; the cell library must not."""
    c9 = load(9, "common")
    lib = load(16, "common").cell_library()
    sw = c9.water_sa_2200()
    sc = c9.other_n()["NAl_clad"] * c9.xs("Al-27", "sigma_g")
    water = float(lib["water"].sig_a[2]) / sw
    clad = float(lib["clad"].sig_a[2]) / sc
    assert abs(water - clad) < 0.005
    thick = load(16, "l_puzzle").thick_constants()[1] / sw
    assert thick - clad > 0.15


def test_two_solvers_share_a_wrong_input():
    """Collision probabilities and characteristics agree for either water
    constant, so their agreement says nothing about the constant."""
    lp = load(16, "l_puzzle")
    lib = load(16, "common").cell_library()
    good = (lp.cp(lib)["share"][0], lp.moc(lib)["share"][0])
    bad_lib = lp.with_thick(lib)
    bad = (lp.cp(bad_lib)["share"][0], lp.moc(bad_lib)["share"][0])
    assert abs(good[0] - good[1]) < 2e-4
    assert abs(bad[0] - bad[1]) < 2e-4
    assert good[0] - bad[0] > 0.015


def test_chord_of_cell_means():
    """FD current over true current for phi = sinh(x/L): the unknown of the
    program is the mean of a cell, so the ratio is (sinh y / y)^2."""
    L, h = 1.51, 4.05
    y = h / (2 * L)
    x = (np.arange(200000) + 0.5) / 200000 * h
    mean = np.sinh(x / L).mean()
    assert abs(2 * mean / h * L - (math.sinh(y) / y) ** 2) < 1e-6
    assert abs((math.sinh(y) / y) ** 2 - 1.76) < 0.005


def test_table_lix_counts():
    c = load(16, "l_checks")
    rows = c.table_rows()
    assert len(rows) == 252
    ratio = np.array([float(r["C81"]) / float(r["E"]) for r in rows])
    assert abs(ratio.mean() - 0.99982) < 1e-5
    assert abs(ratio.std(ddof=1) - 270e-5) < 1e-5


def test_collapsed_constants_return_the_monte_carlo_k():
    """Consistency, not validation: the same constants, two solvers."""
    c = load(16, "l_checks")
    runs = [x for x in c.bound_runs() if x["bound"]]
    kmc, smc = c.mean_k(runs)
    text = open(os.path.join(os.path.dirname(__file__), "..", "ch16", "expected",
                             "l_collapse.txt"), encoding="utf-8").read()
    k = float(next(x for x in text.splitlines() if x.startswith("everything")).split()[1])
    assert abs(k - kmc) < 3 * smc


def test_kinf_from_printed_constants():
    sa1, sa2, nf1, nf2, s12 = 0.00694, 0.1241, 0.00645, 0.2287, 0.02374
    k = lambda a2: (nf1 + nf2 * s12 / a2) / (sa1 + s12)
    assert abs(k(sa2) - 1.636) < 5e-4
    assert abs(k(1.01 * sa2) / k(sa2) - 1 + 0.0086) < 1e-4


def test_two_hand_meshes_of_the_manufactured_solution():
    """One inner node: A phi = q(a/2) by hand, with h = 5 and h = 2.5 cm."""
    D, sa, a = 1.0, 0.1, 10.0                # any constants: the order is the point
    B = math.pi / a
    q = lambda x: (D * B * B + sa) * math.sin(B * x)
    one = q(5.0) / (2 * D / 25 + sa)
    h = 2.5
    A = np.diag([2 * D / h ** 2 + sa] * 3) - np.diag([D / h ** 2] * 2, 1) - np.diag([D / h ** 2] * 2, -1)
    three = np.linalg.solve(A, [q(2.5), q(5.0), q(7.5)])[1]
    e1, e2 = one - 1, three - 1
    assert 1.8 < math.log(e1 / e2) / math.log(2) < 2.4
