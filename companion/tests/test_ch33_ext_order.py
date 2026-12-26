"""Chapter 33 extra lesson f4 (layer order): hand-checked values."""
import math

import pytest

from homayoun.chapters import load

m = load(33, "model")
O = load(33, "model_order")
L = load(33, "l_order")


def test_removal_of_polyethylene_by_hand():
    # 0.94 (0.143723 * 0.5990 + 0.856277 * 0.0502) = 0.12134 /cm
    pe = L.layer_pe()
    assert pe["sig_r"] == pytest.approx(0.12134, rel=1e-3)
    assert L.layer_pb(5.0)["sig_r"] == pytest.approx(11.35 * 0.0104, rel=1e-9)


def test_fast_group_does_not_know_the_order():
    pe = L.layer_pe()
    a = L.run("pe-pb", pe)["fast"]
    b = L.run("pb-pe", pe)["fast"]
    assert a == b
    assert a == pytest.approx(0.04895, rel=1e-3)   # 0.0883 * 0.5542


def test_hand_model_two_layer_case():
    pe = L.layer_pe()
    a = L.local_capture("pe-pb", pe)
    b = L.local_capture("pb-pe", pe)
    assert a["emit"] == pytest.approx(0.9117, abs=1e-4)
    assert b["emit"] == pytest.approx(0.5053, abs=1e-4)
    assert a["surv"] == pytest.approx(0.5064, abs=2e-4)
    assert a["pb_cut"] == pytest.approx(0.0819, abs=2e-4)
    assert a["escape"] == pytest.approx(0.0415, abs=2e-4)
    assert b["escape"] == pytest.approx(0.2807, abs=2e-4)


def test_finite_differences_balance():
    pe = L.layer_pe()
    q = L.run("pb-pe", pe)
    s, lay = q["sol"], q["layers"]
    removed = sum(sum(s["fast"][s["lay"] == i] * s["h"][s["lay"] == i])
                  * lay[i]["sig_r"] for i in range(2))
    absorbed = sum(q["cap"].values())
    # slow neutrons made = captured + leaked through the front and back
    assert removed == pytest.approx(absorbed + s["j_front"] + s["j_back"],
                                    rel=1e-9)


def test_finite_differences_against_closed_form():
    for x, fd, ex in L.fd_check():
        assert fd == pytest.approx(ex, rel=6e-3)


def test_lead_first_lets_more_gamma_out():
    pe = L.layer_pe()
    a = L.run("pe-pb", pe)["esc"]["kerma_e1"]
    b = L.run("pb-pe", pe)["esc"]["kerma_e1"]
    assert b > 5.0 * a


def test_borated_layer_captures_in_boron():
    bpe = L.layer_pe(0.05)
    assert bpe["sa_b"] / bpe["sig_a"] == pytest.approx(0.987, abs=1e-3)
