"""Design studio DS-IV (chapter 4 of the teaching report): hand-checked tests.

The DS-IV programs only gather other chapters' results (read by name); these
tests check, by hand arithmetic, the relations the studio teaches, and that
every number typed in the studio text is the number the programs give now.
They never call Report.save (outputs are written by run_all only).
"""
import io
import math
import os
import re

import pytest

from homayoun.chapters import load

prod = load(31, "ds4_prod")
basis = load(31, "ds4_basis")
led = load(31, "ds4_ledger")
cdr = load(31, "ds4_cdr")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))


@pytest.fixture(scope="module")
def s():
    return prod.solve()


@pytest.fixture(scope="module")
def v():
    return basis.vial()


def grow(sat, minutes, t12):
    return sat * (1 - 2 ** (-minutes / t12))


def test_need_and_beam_time_by_hand(s):
    chain = 2 ** (-90 / 109.77) * 0.95 * 0.7251 * 0.98
    assert s["nd"]["eob1"] == pytest.approx(17.42 / chain, rel=2e-3)
    for key, sat in (("Ch 29", 8.097 * 50), ("guide", 166.5 / 0.3154)):
        assert grow(sat, s["bm"]["mins"][key], 109.77) == pytest.approx(
            s["nd"]["eob1"], rel=1e-3)
    assert grow(4.683 * 20, s["bm"]["tcu"], 762) == pytest.approx(5.134, rel=1e-3)


def test_one_cause_explains_the_two_windows(s):
    """Chapter 28's programme on Chapter 29's window gives Chapter 29's number."""
    bm = s["bm"]
    assert bm["same"]["F-18"] == pytest.approx(bm["hour"]["Ch 29"], rel=1e-5)
    assert bm["same"]["Cu-64"] == pytest.approx(bm["cu29"], rel=1e-5)


def test_lutetium_capsule_by_hand(s):
    n0, lam, t = 2.0651e19, 1.20743e-6, 7 * 86400
    f = 0.3038 * 0.9953
    r, b = 5.9415e-7 * f, 1.5887e-7 * f
    a = lam * n0 * r / (lam + b - r) * (math.exp(-r * t) - math.exp(-(lam + b) * t))
    assert s["lu"]["real"][0] == pytest.approx(a / 1e9, rel=1e-3)
    assert s["lu"]["real"][1] == pytest.approx(a / 1e9 * 2 ** (-2.5 / 6.644), rel=1e-3)
    assert s["lu"]["siteday"] == pytest.approx(8 / 84)


def test_three_day_capsule_and_time_bases_by_hand(s):
    lu, lam = s["lu"], 1.2074e-6
    r, a, t = 1.797e-7, 1.2555e-6, 3 * 86400
    act = lam * 2.0651e19 * r / (a - r) * (math.exp(-r * t) - math.exp(-a * t))
    assert lu["short"] == pytest.approx(act / 1e9 * 2 ** (-2.5 / 6.644), rel=2e-3)
    assert lu["short_day"] == pytest.approx(4 / 84)
    assert lu["best_gain"] > lu["short_gain"] > 0
    assert 52.18 * 8 / (12 * 33.01 * 9.128) == pytest.approx(
        lu["siteday"] * lu["all_weeks"], rel=1e-3)


def test_heat_takes_the_shielding_once():
    """Own rate at the trap centre over the rate behind the Chapter 23 value."""
    ht = basis.heating()
    assert 5.941e-7 * 1.783 * 0.2639 == pytest.approx(ht["r23"], rel=2e-3)
    own = 13.06 * 0.60 / 0.80 * (1.797e-7 * 1.783) / 2.795e-7
    assert ht["own"] == pytest.approx(own, rel=2e-3)
    assert ht["new"] == pytest.approx(8.48 + 0.04 + own, rel=2e-3)


def test_two_instruments_are_those_of_chapter_30(v):
    assert v["zz0"] == pytest.approx(v["z30"][0], abs=0.01)
    assert v["zz1"] == pytest.approx(v["z30"][1], abs=0.01)
    assert v["zz0"] < -2 < abs(v["zz1"]) < 0.1


def test_the_tail_edge_explains_the_two_westcott_ratios():
    sp = led.spectrum()
    assert sp["moved"] == pytest.approx(sp["integral"], rel=2e-3)
    assert sp["sharp"] == pytest.approx(3.35 / 3.11, rel=0.01)


def test_position_day_values_decide_the_tubes(s):
    st, ho = s["al"]["step"], s["al"]["hot"]
    si = st["kg"] / st["fpd"]
    assert si == pytest.approx(ho["kg"] / ho["fpd"], rel=1e-6)
    assert s["tube"] / st["fpd"] < si < s["tube"] / ho["fpd"]


def test_sharing_by_hand_is_the_programme(s):
    for key in ("step", "hot", "hot_w"):
        for hand, row in zip(s["hv"][key]["v"], s["al"][key]["rows"]):
            assert hand == pytest.approx(row[3], rel=1e-6)
    assert [s["al"][k]["best"][0] for k in ("step", "hot", "hot_w")] == [1, 2, 0]


def test_fission_count_by_hand():
    fi = basis.fission()
    assert fi["p_world"] == pytest.approx(10000 / (36688 * 0.19393), rel=1e-3)
    six = 11.436 * 0.19393
    assert fi["cap_hot"]["per_week"] == pytest.approx(
        12 * 4 * six * 9.128 / (365.25 / 7), rel=1e-3)


def test_impurities_by_hand(v):
    assert v["r90"] == pytest.approx(
        v["r0"] * 2 ** (-90 / 9.96) / 2 ** (-90 / 109.77), rel=5e-3)
    assert v["hand60"] == pytest.approx(v["m60"], rel=1e-3)
    assert v["r0"] > v["r90"] and v["m21"] > v["m60"] > v["m0"]


def test_ledger_rows_and_cdr_tags():
    rs = led.rows()
    for x in rs:
        assert x["kind"] in led.KIND
        assert x["cure"] in ("write", "calculate", "measure", "decide", "none")
        if "درصد" in x["diff"]:
            assert "بر پایه" in x["diff"]
    kinds, cures = [x["kind"] for x in rs], [x["cure"] for x in rs]
    # the sentences of the studio that count the rows
    assert len(rs) == 12
    assert [kinds.count(k) for k in ("basis", "definition", "data", "model",
                                     "open", "none")] == [5, 4, 1, 0, 1, 1]
    assert [cures.count(k) for k in ("write", "calculate", "measure", "decide")] \
        == [7, 2, 1, 1]
    assert [x["key"] for x in rs if x["tested"]] == ["f18", "cu64", "tubes", "spectrum"]
    assert all(r[3] in ("(م)", "(ج)", "(ب)") for r in cdr.rows())


def test_numbers_typed_in_the_studio(s, v):
    nd, bm, dy, lu, al, cb = (s[k] for k in ("nd", "bm", "day", "lu", "al", "cb"))
    ht, fi = basis.heating(), basis.fission()
    h, mn, st, ho = bm["hour"], bm["mins"], al["step"], al["hot"]
    val = lambda k, n: al[k]["rows"][n][3]  # noqa: E731
    says = [
        ("127.7", f"{h['Ch 29']:.1f}"), ("129.3", f"{h['Ch 28 foil']:.1f}"),
        ("131.1", f"{h['Ch 28 no foil']:.1f}"), ("166.5", f"{bm['guide']:.1f}"),
        ("45.5", f"{nd['eob1']:.1f}"), ("17.42", f"{nd['disp']:.2f}"),
        ("0.5665", f"{2 ** (-90 / bm['t12']):.4f}"),
        ("0.3824", f"{nd['phi']:.4f}"), ("45.55", f"{nd['eob']:.2f}"),
        ("30.75", f"{nd['disp'] / 2 ** (-90 / bm['t12']):.2f}"),
        ("5.13", f"{nd['cu_eob']:.2f}"), ("2747", f"{nd['lu_year']:.0f}"),
        ("52.65", f"{nd['lu_year'] * 7 / 365.25:.2f}"),
        ("404.9", f"{bm['sat']['Ch 29']:.1f}"), ("93.7", f"{bm['satcu']:.1f}"),
        ("528", f"{bm['sat']['guide']:.0f}"), ("18.9", f"{mn['Ch 29']:.1f}"),
        ("18.88", f"{mn['Ch 29']:.2f}"),
        ("14.3", f"{mn['guide']:.1f}"), ("62", f"{bm['tcu']:.0f}"),
        ("17.8", f"{bm['linear']:.1f}"), ("863", f"{dy['p_w']:.0f}"),
        ("37", f"{dy['p_foil']:.0f}"), ("56.3", f"{dy['more']:.1f}"),
        ("48", f"{grow(bm['sat']['Ch 29'], 20, bm['t12']):.0f}"),
        ("978", f"{dy['p_w'] * mn['Ch 29'] * 60 / 1e3:.0f}"),
        ("0.3024", f"{lu['fac']:.4f}"), ("1787", f"{lu['real'][0]:.0f}"),
        ("1372", f"{lu['one']:.0f}"), ("1164", f"{lu['simple']:.0f}"),
        ("0.46", f"{100 * lu['share']:.2f}"),
        ("9.5", f"{100 * lu['siteday']:.1f}"),
        ("1.57", f"{100 * s['sumh']:.2f}"), ("20.2", f"{100 * s['sumday']:.1f}"),
        ("33.01", f"{cb['fpd_hot']:.2f}"), ("40.14", f"{cb['fpd40']:.2f}"),
        ("9.128", f"{cb['cpy_hot']:.3f}"), ("7.749", f"{cb['cpy40']:.3f}"),
        ("11.2", f"{ht['own']:.1f}"), ("19.7", f"{ht['new']:.1f}"),
        ("11.5", f"{100 * lu['siteday'] * lu['all_weeks']:.1f}"),
        ("4.8", f"{100 * lu['short_day']:.1f}"), ("745", f"{lu['short']:.0f}"),
        ("3.6", f"{lu['best_d']:.1f}"), ("9", f"{100 * lu['best_gain']:.0f}"),
        ("19", f"{100 * lu['thin_gain']:.0f}"), ("5.7", f"{lu['cycle_weeks']:.1f}"),
        ("1.182", f"{1 / lu['cut_low']:.3f}"), ("1.145", f"{lu['cut_dep']:.3f}"),
        ("0.65", f"{100 * lu['burn_lo']:.2f}"), ("0.65", f"{-100 * lu['burn_hi']:.2f}"),
        ("1.797", f"{1e7 * lu['r_eff']:.3f}"), ("0.480", f"{1e7 * lu['b_eff']:.3f}"),
        ("1.78", f"{ht['up']:.2f}"), ("3.20", f"{1e7 * ht['r_here']:.2f}"),
        ("2.80", f"{1e7 * ht['r23']:.2f}"),
        ("21.6", f"{ht['lu'][3]:.1f}"), 
        ("11.37", f"{ht['mox']:.2f}"), ("0.22", f"{ht['p_new']:.2f}"),
        ("36688", f"{fi['eob_per_MW']:.0f}"), ("1.41", f"{fi['p_world']:.2f}"),
        ("1.76", f"{fi['p_world'] / 0.8:.2f}"), ("1.22", f"{fi['p_7d']:.2f}"),
        ("7.3", f"{fi['u_week']:.1f}"), ("67", f"{fi['u_core_week']:.0f}"),
        ("2.25", f"{fi['g_7d_12h']:.2f}"), ("23", f"{fi['kg_world']:.0f}"),
        ("2.218", f"{fi['six_per_capsule']:.3f}"),
        ("18.6", f"{fi['cap_hot']['per_week']:.1f}"),
        ("0.19", f"{100 * fi['cap_hot']['share']:.2f}"),
        ("1.228", f"{v['n1h']:.3f}"), ("0.91", f"{v['n_run']:.2f}"),
        ("6.7", f"{1e5 * v['r90']:.1f}"), ("2.56", f"{1e4 * v['m60']:.2f}"),
        ("1.63", f"{1e3 * v['m21']:.2f}"), ("6.9", f"{v['double']:.1f}"),
        ("0.60", f"{v['U_vial']:.2f}"), ("0.01736", f"{v['u_dc']:.5f}"),
        ("1.842", f"{v['dc0']:.3f}"), ("2.008", f"{v['dc1']:.3f}"),
        ("2.004", f"{v['hp']:.3f}"), ("0.0319", f"{v['udc0']:.4f}"),
        ("0.0401", f"{v['udc1']:.4f}"), ("0.0279", f"{v['uhp']:.4f}"),
        ("1.090", f"{v['geo']:.3f}"), ("8.1", f"{-v['gap0']:.1f}"),
        ("0.18", f"{v['gap1']:.2f}"), ("3.8", f"{-v['zz0']:.1f}"),
        ("0.07", f"{v['zz1']:.2f}"),
        ("75.2", f"{st['kg'] / st['fpd']:.1f}"),
        ("69.8", f"{s['tube'] / st['fpd']:.1f}"), ("84.8", f"{s['tube'] / ho['fpd']:.1f}"),
        ("123", f"{7.8 * 50 * (1 - 2 ** (-60 / bm['t12'])):.0f}"),
        ("151", f"{9.6 * 50 * (1 - 2 ** (-60 / bm['t12'])):.0f}"), ("30", f"{v['guide']:.0f}"),
        ("3019.9", f"{st['kg']:.1f}"), ("2483.5", f"{ho['kg']:.1f}"),
        ("137.6", f"{st['batches']:.1f}"), ("6.41", f"{st['need_ntd']:.2f}"),
        ("429", f"{val('step', 1) - val('step', 0):.0f}"),
        ("220", f"{val('step', 1) - val('step', 2):.0f}"),
        ("316.5", f"{val('hot', 1) - val('hot', 0):.1f}"),
        ("180.9", f"{val('hot_w', 0) - val('hot_w', 1):.1f}"),
        ("7.004", f"{ho['need_ntd'] + s['hv']['hot']['p_naa']:.3f}"),
        ("1.44", f"{al['spread']['pitch 4']['ratio']:.2f}"),
        ("0.41", f"{al['spread']['pitch 5']['ratio']:.2f}"),
        ("14.4", f"{al['spread']['pitch 5']['need_ntd']:.1f}"),
        ("16.2", f"{ho['need_ntd'] / al['spread']['pitch 5']['ratio']:.1f}"),
    ]
    path = os.path.join(ROOT, "chapters", "31", "_31-zz-ds4.qmd")
    text = io.open(path, encoding="utf-8").read()
    for printed, now in says:
        assert printed == now, f"studio text says {printed}, programs {now}"
        assert re.search(r"(?<![\d.])" + re.escape(printed) + r"(?![\d]|\.\d)",
                         text), f"{printed} no longer in the studio text"
    # words that stand for a number
    assert lu["short_weeks"] == pytest.approx(14, abs=0.5)
    assert -ht["drop"] == pytest.approx(9, abs=0.6)
    assert lu["iso_ratio"] == pytest.approx(0.95, abs=0.01)
    assert lu["n"] == 4 and s["reb"]["Lu-177"]["n40"] == 5
    assert 11.436 / 5 / 480600 == pytest.approx(5e-6, rel=0.06)
    for k in ("step", "hot", "hot_w"):          # the table of values, 0/1/2 tubes
        for x in al[k]["rows"]:
            t = f"{x[3]:.1f}"
            assert f"${t[:2]}\\,{t[2:]}$" in text
    assert nd["sa_cy"] / nd["sa_re"] == pytest.approx(31000, rel=0.02)
    assert nd["lu_year"] * 7 / 365.25 * 26 == pytest.approx(lu["one"], rel=0.01)
    assert 1 / fi["cap_hot"]["share"] > 500
    assert v["over"] == pytest.approx(80, abs=4)
    assert 365.25 / cb["cpy_hot"] - cb["fpd_hot"] == pytest.approx(7, abs=0.1)
    assert 1e6 * nd["eob1"] * 1e9 * bm["t12"] * 60 / math.log(2) / 6.022e23 \
        * 18e3 == pytest.approx(13, abs=0.5)
