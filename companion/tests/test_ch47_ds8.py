"""Design studio DS-VIII (chapter 8 of the teaching report): hand-checked tests.

One ground motion through a roof box, a pool wall, a footing and a buried tank.
Hand arithmetic of every relation the studio teaches, and the numbers typed in
its text against what the programs give now. Nothing here writes a file.
"""
import glob
import io
import math
import os
import re

import pytest

from homayoun import data
from homayoun.chapters import load

lib = load(47, "ds8_lib")
lev = load(47, "ds8_levels")
pool = load(47, "ds8_pool")
found = load(47, "ds8_found")
cdr = load(47, "ds8_cdr")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CH = os.path.join(ROOT, "chapters", "47")


def read(name):
    with io.open(os.path.join(CH, name), encoding="utf-8") as fh:
        return fh.read()


@pytest.fixture(scope="module")
def c():
    return lib.classes()


def test_classes_and_the_ground(c):
    assert c["SC-B"]["a"] == pytest.approx(0.242167 * (0.420943 / 0.242167) ** 0.4510, rel=2e-4)
    assert [round(x["a"], 3) for x in c.values()] == [0.246, 0.311, 0.422, 0.627]
    assert c["SC-D"]["a"] / c["SC-A"]["a"] == pytest.approx(2.54, abs=0.005)
    assert c["SC-A"]["life"] == pytest.approx(1 - math.exp(-0.12))


def test_box_has_a_threshold(c):
    b = lev.box_rows()
    a = 2.4968 * c["SC-D"]["a"]
    assert b["SC-D"]["stiff"]["T"] == pytest.approx(39.24 * (a - 0.8) / 3, rel=1e-3)
    assert b["SC-A"]["stiff"]["T"] == b["SC-B"]["stiff"]["T"] == 0
    assert b["SC-C"]["stiff"]["T"] > 0 and b["SC-A"]["mean30"]["T"] == pytest.approx(0.19, abs=0.01)
    assert b["SC-D"]["soft"]["T"] / b["SC-A"]["soft"]["T"] == pytest.approx(3.27, abs=0.01)
    # the roof goes down at half its horizontal acceleration: a = 0.8 (1 - a/2)
    assert lib.box_onset(0.5) == pytest.approx(0.8 / 1.4)
    r = b["SC-A"]["stiff"]["a"]
    assert lib.box(r, r / 2)["T"] == pytest.approx(39.24 * (r - 0.8 * (1 - r / 2)) / 3, rel=1e-3)
    assert lib.box(0.571, 0.2855)["T"] == 0 < lib.box(0.572, 0.286)["T"]
    assert lib.rate(lib.ground(7e-4)) == pytest.approx(7e-4)
    assert 1 / lib.rate(0.8 / lib.roof()["up"]) == pytest.approx(1096, abs=2)


def test_two_limiting_walls(c):
    x, w = lib.wall(c["SC-D"]["a"]), lib.wall_inputs()
    assert x["Mown"] == pytest.approx(2300 * 1.5 * 49 / 2 * 9.80665 * c["SC-D"]["a"] / 1e3)
    assert x["push"] == pytest.approx(6 * x["M"] / 1.5 ** 2 / 1e3)
    assert x["total"] == pytest.approx(1.495 + 1.022 + 1.385, abs=2e-3)
    # the quoted wall force of Chapter 46: half of V_i over the width
    assert x["F"] * 0.3 / c["SC-D"]["a"] == pytest.approx(lib.val(46, "housner.reference_pool.impulsive_base_shear") / 8, rel=2e-4)
    # no mixture of the two walls exceeds the larger end
    top = max(x["total"], w["heat"])
    assert all(pool.mixture(c["SC-D"]["a"], r / 20, s) <= top + 1e-12 for r in range(21) for s in (1, -1))
    for n, r in (("SC-A", 0.375), ("SC-D", 0.605)):
        a = c[n]["a"]
        r0 = pool.share_equal(a)
        assert r0 == pytest.approx(r, abs=1e-3)
        assert r0 * w["heat"] == pytest.approx((1 - r0) * lib.wall_slope() * a)
    mid = [round(pool.mixture(a, 0.3, s), 2) for a in (0, c["SC-A"]["a"], c["SC-D"]["a"]) for s in (1, -1)]
    assert mid == [1.52, 0.57, 2.18, 1.24, 3.20, 2.26]
    assert mid[4] > w["fct"] > mid[5]                       # the sign of the difference decides there
    lim = pool.limits()
    assert (round(lim["base"], 2), round(lim["weight"], 2), round(lim["flexible"], 2)) == (0.26, 0.30, 0.18)
    assert lim["flexible"] < c["SC-A"]["a"] < lim["base"]
    v = pool.variations(c["SC-D"]["a"])
    assert v["fw"] < v["f"] and v["fw"] == pytest.approx(14.4, abs=0.1) and v["flexible_water"] == pytest.approx(4.8, abs=0.05)
    assert v["tall"] - v["base"] == pytest.approx(x["own"] * (7.5 ** 2 / 49 - 1))
    assert (round(v["no_own"], 2), round(v["vertical"], 2), round(v["flexible"], 1)) == (2.52, 4.37, 5.1)
    EI = 28e9 * 1.5 ** 3 / 12
    assert v["f"] == pytest.approx(3.516 / 2 / math.pi * math.sqrt(EI / (3450 * 7 ** 4)))


def test_slow_wave_needs_its_own_acceleration(c):
    s = lib.slosh(c["SC-D"]["a"])
    assert s["eta"] == pytest.approx(0.170, abs=1e-3) and s["wrong"] == pytest.approx(2.54, abs=5e-3)
    assert lib.record()[3][-1] == pytest.approx(20.0)      # the record lasts 20 s
    assert lib.wave_share() == pytest.approx((0.58, 1.018), abs=2e-3)
    flo = data.reg("st.ground_motion")["f_lo_Hz"]
    assert 1 / s["T"] < flo == 0.4                          # no motion at the frequency of the wave
    assert lib.slow_ratio(flo)[0] == pytest.approx(0.10, abs=0.01)
    assert lib.slow_ratio(0.1)[0] == pytest.approx(0.50, abs=0.01)


def test_footing_ratio_is_two_steps(c):
    f = lib.footing()
    assert f["elastic475"] / f["kh"] == pytest.approx(f["half"] * f["per_g"])
    assert (round(f["kh"], 3), round(f["elastic475"], 3), round(f["per_g"], 2)) == (0.121, 0.439, 1.81)
    assert f["e"] < f["B"] / 6 < 2 * f["elastic475"] < f["B"] / 2
    assert f["per_g"] * c["SC-D"]["a"] / f["kh"] == pytest.approx(2.59 * 2 * 1.81, rel=3e-3)
    q = f["Q"] / f["B"]
    assert [round(q * (1 + k * 6 * f["e"] / f["B"])) for k in (1, -1)] == [259, 41]
    assert found.bearing(f["e"])["none"] == pytest.approx(2.44, abs=5e-3)
    b = found.bearing()
    assert b["upper"] == pytest.approx(lib.val(47, "bearing.fs_strip_design"))
    assert b["none"] == pytest.approx(lib.val(47, "bearing.fs_strip_Ngamma_no_surcharge"), rel=1e-4)


def test_tank_and_the_weight_of_water(c):
    t = lib.tank()
    assert t["f0"] == pytest.approx(lib.val(47, "groundwater.tank_flotation_factor_100a"), rel=1e-9)
    assert 1 - 1 / t["f0"] == pytest.approx(0.04615, abs=1e-5)
    assert t["dp"] == pytest.approx(9.81 * t["rise"])
    fixed = [lib.flotation(t["f0"], x["a"] / 2, False) for x in c.values()]
    assert fixed == pytest.approx([0.9192, 0.8855, 0.8271, 0.7199], abs=1e-4)
    # with the water lighter too, numerator and denominator carry the same factor
    k = c["SC-D"]["a"] / 2
    assert t["W"] * (1 - k) / (t["U"] * (1 - k)) == pytest.approx(lib.flotation(t["f0"], k, True))


def test_waters_have_different_bases():
    w = found.waters()
    assert w["net"] * 1.2 == pytest.approx(w["design"])
    assert w["scenario"] == pytest.approx((443.14 + 280) * 1.2, rel=1e-4)
    assert w["per_day"] == pytest.approx(28 * 0.0534, rel=2e-3) and round(w["days"]) == 187


def test_chain_and_what_survives():
    x = cdr.chain()
    assert x["V"]["ratio"] == pytest.approx(x["a"]["ratio"]) and x["T"]["ratio"] is None
    assert x["wet"]["ratio"] == pytest.approx(1.60, abs=5e-3) and x["nobend"]["ratio"] == 1
    assert (round(x["T"]["plus"], 1), round(x["wet"]["plus"], 1), round(x["f_const"]["plus"], 1)) == (20.5, 6.2, -4.6)
    # a changed coefficient weighs less than the class, at both classes and with both frequency errors
    for cls, frac in (("SC-D", 0.15), ("SC-A", 0.15), ("SC-D", 0.10)):
        rows = cdr.assumptions(cls, frac)
        assert [r[1] for r in rows] == ["coef"] * 5 + ["form"] * 2
        assert all(q < k for _, kind, _, _, q, k, _ in rows if kind == "coef")
        assert all(k2 == 1.0 for _, kind, *_, k2 in rows if kind == "form")
    q = {n: y for n, _, _, y, *_ in cdr.assumptions()}
    assert q["stiffer"] / q["softer"] == pytest.approx(3.39, abs=0.01)      # end to end it weighs more
    assert "wave" not in q


def test_register_and_programs():
    d = data.reg("ds8.vertical_ratio")
    assert d["vert_over_horiz"] == lib.KV == 0.5
    rule = data.reg("ds8.class_rule")
    assert rule["SC-D"] == ["R"] and set(rule) == {"SC-A", "SC-B", "SC-C", "SC-D"}
    for p in glob.glob(os.path.join(ROOT, "companion", "ch47", "ds8_*.py")):
        with io.open(p, encoding="utf-8") as fh:
            src = fh.read()
        assert "read_rows" not in src and "read_kv" not in src


def test_fragments_are_current():
    for name, fn in (("inputs", lev.inputs), ("chain", cdr.chain_table), ("assume", cdr.assume_table),
                     ("ledger", cdr.ledger), ("cdr", cdr.cdr)):
        assert read(f"_47-gen-ds8-{name}.qmd") == fn(), name


def test_numbers_typed_in_the_text(c):
    t = read("_47-zz-ds8.qmd")
    b, v, tk, w = lev.box_rows(), pool.variations(c["SC-D"]["a"]), lib.tank(), found.waters()
    A, D = lib.wall(c["SC-A"]["a"]), lib.wall(c["SC-D"]["a"])
    s = lib.wall_slope()
    out = [f"${D['total']:.2f}$", f"${A['total']:.2f}$", f"${A['push']:.2f}$", f"${A['own']:.2f}$",
           f"${b['SC-D']['soft']['a']:.2f}$", f"${b['SC-D']['soft']['T']:.1f}$", f"${b['SC-A']['soft']['T']:.1f}$",
           f"${b['SC-D']['stiff']['V']:.1f}$", f"${v['no_own']:.2f}$", f"${v['weight']:.2f}\\ ", f"${v['tall']:.2f}\\ ", f"${v['flexible_water']:.1f}$", f"${v['vertical']:.2f}\\ ",
           f"${v['flexible']:.1f}\\ ", f"${v['k']:.2f}$", f"${s:.2f}$", f"={(2.5 - 1.495) / s:.2f}\\,g",
           f"${0.3 * 1.575:.2f}$", f"${0.7 * s * c['SC-A']['a']:.2f}$", f"${0.7 * s * c['SC-D']['a']:.2f}$",
           f"${s * c['SC-A']['a']:.2f}$", f"${s * c['SC-D']['a']:.2f}$", f"$r={pool.share_equal(c['SC-D']['a']):.2f}$",
           f"${tk['U2']:.0f}$", f"${tk['U']:.0f}$", f"${tk['zeq']:.3f}$", f"${w['scenario'] - w['design']:.0f}$", f"={w['scenario']:.0f}$", f"${w['days']:.0f}$",
           f"={0.8 / 2.4968:.2f}\\,g"]
    for x in out:
        assert x in t, x


def test_text_keeps_labels_and_scope():
    t = read("_47-zz-ds8.qmd")
    for k in ("ds8", "t1", "t2", "t3", "t4", "cdr8"):
        assert "{#sec-ch47-zz-" + k + "}" in t
    for bad in ("ساختمان ایستاد", "گام لرزه‌ای", "بدون خمش", "حوضچه", "آب آتش ", "مقاومت کششی"):
        assert bad not in t, bad
    body = re.sub(r"<!--.*?-->", "", t, flags=re.S)
    assert not re.search(r"\b[AUD]-\d{3}", body)
    assert "1.0491" not in t and "لنگر" not in t and "آبایستا" not in t
