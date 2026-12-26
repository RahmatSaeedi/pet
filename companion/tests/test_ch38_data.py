"""Chapter 38: published counts, the puzzle record and the two-train averages."""
import math

import numpy as np

from homayoun.chapters import load

m = load(38, "model")
c = load(38, "common")
zero = load(38, "l_zero")
beta = load(38, "l_betadata")
tt = load(38, "l_twotrain")
puz = load(38, "l_puzzle")


def test_rod_bounds_match_the_printed_table():
    """IAEA-TECDOC-1922, Table VI-2 as printed (95 % upper; 5 %/95 % for 3 failures)."""
    D = c.data.reg("psa.iaea_te1922")
    n = {k: v["demands"] for k, v in D.items()}
    assert abs(zero.upper(n["rod_cirus"]) / 1.20e-3 - 1) < 0.01
    assert abs(zero.upper(n["rod_apsara"]) / 7.85e-3 - 1) < 0.01
    assert abs(zero.upper(n["rod_dhruva"], 3) / 2.79e-3 - 1) < 0.01
    assert abs(zero.lower(n["rod_nru"], 1) / 2.44e-7 - 1) < 0.01
    assert abs(math.log(2) / n["rod_cirus"] / 2.79e-4 - 1) < 0.01


def test_alpha_posterior_adds_counts():
    a, b = beta.post(153.4, 1)
    assert abs(a - 1.469) < 1e-9 and abs(b - 175.8) < 1e-9
    assert abs(a / (a + b) - 0.0083) < 5e-5


def test_puzzle_record():
    b = puz.beta_from_record()
    assert abs(b - 0.1002) < 1e-4
    u = 0.01
    assert abs(12000 * ((0.9 * u) ** 2 + 0.1 * u) - 12.97) < 0.01


def test_two_train_averages():
    x = 2e-6 * 8760
    assert abs(tt.mean_product(0.0) / (x * x / 3) - 1) < 0.02
    assert abs(tt.mean_product(0.5) / (5 * x * x / 24) - 1) < 0.02


def test_two_train_average_by_midpoint_sum():
    """Independent of the program: midpoint sum of t (t + 1/2) on [0, 1/2]."""
    t = (np.arange(10000) + 0.5) / 20000
    assert abs(2 * np.sum(t * (t + 0.5)) / 20000 - 5 / 24) < 1e-7


def test_mgl_shares_add_up():
    q, b, g = 3e-3, 0.1, 0.5
    q1, q2, q3 = (1 - b) * q, b * (1 - g) * q / 2, b * g * q
    assert abs(q1 + 2 * q2 + q3 - q) < 1e-18
    assert abs(3 * q1 ** 2 + 3 * q2 + q3 - 3.97e-4) < 1e-6


def test_event_tree_uses_cut_table():
    """The hand route of the reader: basic events times each other."""
    p = c.dhr_p()
    top = p["CCF_SP"] * p["MAKEUP"] + p["NOREC"] * p["FLAP"] * p["OPER"] * (p["EDG_FTR"] + p["EDG_FTS"])
    assert abs(top / m.rare_event(m.mocus(c.DHR_TREE, "DHR_FAIL", c.HOUSE_LOOP), p) - 0.9685) < 1e-3
