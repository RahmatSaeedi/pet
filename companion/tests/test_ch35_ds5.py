"""Design studio DS-V (chapter 5 of the teaching report): hand-checked tests.

The DS-V programs gather the results of Chapters 32-35 by name; these tests
check, by hand arithmetic, the relations the studio teaches, and that every
number typed in the studio text is the number the programs give now. They
never call Report.save (outputs are written by run_all only).
"""
import glob
import io
import math
import os
import re

import pytest

from homayoun.chapters import load

src = load(35, "ds5_source")
bar = load(35, "ds5_barrier")
dose = load(35, "ds5_dose")
led = load(35, "ds5_ledger")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CH = os.path.join(ROOT, "chapters", "35")


@pytest.fixture(scope="module")
def v():
    s = src.source()
    return dict(s=s, w=src.wall(s), t=bar.thickness(), c=bar.cyclotron(), b=dose.bedside(),
                h=dose.behind(), wo=dose.worth(), g=dose.badge())


def test_patient_rates_by_hand(v):
    point = 0.1345 * 250
    assert v["s"]["rate_1m"] == pytest.approx(point * 0.621, rel=1e-3)
    assert v["s"]["rate_05"] == pytest.approx(point / 0.25 * 0.445, rel=1e-3)
    assert v["s"]["fall"] == pytest.approx(4 * 0.445 / 0.621, rel=1e-3)
    assert v["s"]["visit"] == pytest.approx(v["s"]["visit_own"], rel=2e-3)
    # the agreement is of the products, not of the factors
    assert abs(v["s"]["fb"] / v["s"]["f1"] - 1) > 0.02


def test_wall_by_hand(v):
    w = v["w"]
    assert w["bare"] == pytest.approx(17.914 * 0.75 / 6.25, rel=1e-3)
    assert w["Pb"]["narrow"] == pytest.approx(math.log(w["bare"] / 0.1) / 1.7765, rel=1e-3)
    # behind a wall sized with the narrow beam, buildup and dose over goal are one number
    for key in ("Pb", "con"):
        q = w[key]
        thin = math.exp(-q["mu"] * q["narrow"])
        assert thin == pytest.approx(w["B"], rel=1e-9)
        assert q["over"] == pytest.approx(q["over"] * w["B"] / thin)
    assert w["con"]["over"] > w["Pb"]["over"] > 1


def test_sheets_by_hand(v):
    t, b = v["t"], v["w"]["B"]
    x = math.log((b ** -2.133 - 0.4406 / 1.543) / (1 - 0.4406 / 1.543)) / (1.543 * 2.133)
    assert t["mm"]["archer"] == pytest.approx(10 * x, rel=1e-3)
    assert [t["sheets"][k] for k in ("gate", "archer", "own")] == [13, 14, 14]
    assert t["over"](14) == pytest.approx(math.exp(-(22.4 - 21.06) / 6.5), rel=5e-3)
    assert t["more"] == 2 and t["alone"] < 1 < t["worst"]


def test_annual_dose_is_kerma_times_patients_times_exchange(v):
    """The year is air kerma per patient x patients a year x 1.03 Sv/Gy, so it is
    linear in the patients a day; the body factor belongs to a distance."""
    b = v["b"]
    for k in b["per"]:
        assert b["year"][k] == pytest.approx(b["per"][k] * 7 * 250 * 1.03 / 1000, rel=1e-3)
    assert b["flow"]["bare"] / b["year"]["bare"] == pytest.approx(4.5 / 7, rel=1e-9)
    escort = [x for x in b["tasks"]["bare"] if x[0] == "escort"][0]
    assert escort[3] == pytest.approx(0.1345 * 250 / 0.25 * 0.445 / 60, rel=1e-3)
    far = [x for x in b["tasks"]["distance"] if x[0] == "escort"][0]
    assert far[3] == pytest.approx(0.1345 * 250 * 0.621 / 60, rel=1e-3)


def test_bedside_decides_the_technologist_and_the_wall_the_clerk(v):
    y, h = v["b"]["year"], v["h"]
    assert y["all"] > 80 * h["year"]["sheets"]
    assert y["all"] > h["year"]["none"]                       # even without a wall
    assert y["all"] + h["year"]["none"] < y["bare"] + h["year"]["sheets"]
    # the wall decides on which side of 3 the smallest case falls
    assert y["all"] + h["year"]["sheets"] < 3 < y["all"] + h["year"]["none"]
    assert h["clerk"]["none"] > 20 * 0.1 and h["clerk"]["sheets"] < 0.1
    # the exception: one centimetre in lambda weighs as much as the bedside
    t = v["c"]["t"]
    assert v["c"]["l15"] == pytest.approx(math.exp(t / 14 - t / 15), rel=1e-9)
    # H*(10) against effective dose: same size, no order claimed
    assert v["c"]["l15"] == pytest.approx(y["all"], rel=0.15)


def test_one_patient_basis_on_both_sides(v):
    """Every planned patient comes, on both sides; the other basis multiplies
    BOTH sides by the share that comes, and the bedside by 4.5/7 as well."""
    b, h = v["b"], v["h"]
    come = v["t"]["fac"]["come"]
    assert come == pytest.approx(0.85 * 0.95)
    assert h["bare"] == pytest.approx(2.1497 * 0.5 * (2.5 / 3.2) ** 2 * v["t"]["fac"]["body"], rel=1e-3)
    for k in h["year"]:
        assert h["expected"][k] / h["year"][k] == pytest.approx(come)
    for k in b["year"]:
        assert b["expected"][k] / b["year"][k] == pytest.approx(come * 4.5 / 7)
    # what turns round, and what stays
    assert b["expected"]["all"] < 1.8 < b["year"]["all"]
    assert b["expected"]["all"] + h["expected"]["none"] < 3 < b["year"]["all"] + h["year"]["none"]
    assert b["expected"]["all"] > 2 * h["expected"]["none"]


def test_measured_patient_lands_on_the_constraint(v):
    b = v["b"]
    assert b["s152"] == pytest.approx(0.067 / (0.1345 * 0.6846 * 0.512 * 1.11), rel=0.01)
    assert b["strong"] == pytest.approx((0.3114 + b["s152"] * 1.0457) * 1.8025, rel=1e-3)
    assert abs(b["strong"] / 3 - 1) < 0.02          # a 10 % measurement does not decide


def test_worth_of_a_step(v):
    wo = v["wo"]
    assert wo["capital"]["sheet"] == pytest.approx(0.0178e-3 * 1e5 / 0.06505, rel=5e-3)
    assert wo["saved"]["shield"] == pytest.approx(0.9 * 5.741 * 1.8025, rel=1e-3)
    ratio = wo["saved"]["shield"] / wo["saved"]["sheet"]
    assert ratio == pytest.approx(wo["year"]["shield"] / wo["year"]["sheet"])    # alpha cancels
    assert ratio > 500
    assert wo["saved"]["assay first"] == pytest.approx(10 * wo["saved"]["assay last"], rel=1e-6)


def test_badge_probabilities(v):
    g = v["g"]["groups"]
    for x in g.values():
        assert x["seen"] >= 0.05 - 1e-4
        assert x["twelve"] == pytest.approx((1 - x["seen"]) ** 12)
    assert g["no dose"]["twelve"] == pytest.approx(0.95 ** 12, rel=1e-3)
    assert g["office, no wall"]["twelve"] < 1e-6
    # on a wall there is no body behind the badge: H*(10), from kerma
    assert v["g"]["wall"]["sheets"]["d"] == pytest.approx(1.231 * v["h"]["at_wall"], rel=1e-6)
    assert v["g"]["apart"] > 3.29                             # farther apart than 2 k


def test_patient_strength_that_reaches_the_constraint(v):
    k = v["b"]["k3"]
    assert (0.3114 + k * 1.0457) * 1.8025 == pytest.approx(3.0, rel=1e-3)
    assert 3 > v["b"]["strong"] > v["b"]["year"]["all"] > 1.8
    assert v["b"]["longer"] * v["b"]["year"]["all"] == pytest.approx(3.0)


def test_ledger_rows():
    rs = led.rows()
    kinds, cures = [x["kind"] for x in rs], [x["cure"] for x in rs]
    assert len(rs) == 10
    assert [kinds.count(k) for k in ("basis", "definition", "data", "model", "open", "none")] == [2, 4, 1, 0, 2, 1]
    assert [cures.count(k) for k in ("write", "measure", "decide", "none")] == [5, 3, 1, 1]
    assert [x["key"] for x in rs if x["tested"]] == ["mu", "near", "patients"]
    mu = led.two_mu()
    assert mu["moved"] == pytest.approx(mu["no"], rel=1e-9)
    for x in rs:
        if "درصد" in x["diff"]:
            assert "بر پایه" in x["diff"]


def test_every_number_in_the_text_is_current(v):
    s, w, t, b, h, wo, g, c = (v[k] for k in ("s", "w", "t", "b", "h", "wo", "g", "c"))
    k = {x[0]: x[3] for x in b["tasks"]["bare"]}
    sy = b["tasks"]["all"][1][3]
    gr = g["groups"]
    says = [
        ("33.6", s["rate_point"], 1), ("20.9", s["rate_1m"], 1), ("59.9", s["rate_05"], 1),
        ("374", b["tasks"]["bare"][1][2], 0), ("2.9", s["fall"], 1), ("2.87", s["fall"], 2),
        ("17.9", s["visit"], 1), ("13.4", s["d1"], 1), ("2.15", w["bare"], 2), ("0.0465", w["B"], 4),
        ("3.07", math.log(1 / w["B"]), 2), ("1.73", w["Pb"]["narrow"], 2), ("15.1", w["con"]["narrow"], 1),
        ("0.0838", h["trans"]["narrow"], 4), ("0.190", w["con"]["over"] * w["B"], 3),
        ("1.8", w["Pb"]["over"], 1), ("4.1", w["con"]["over"], 1),
        ("44", 100 * (1 - 1 / w["Pb"]["over"]), 0), ("76", 100 * (1 - 1 / w["con"]["over"]), 0),
        ("0.0286", w["Pb"]["n_ref"], 4), ("0.0548", w["Pb"]["b_ref"], 4), ("1.9", w["Pb"]["build"], 1),
        ("48", 100 * w["Pb"]["scattered"], 0), ("2.09", t["mm"]["archer"] / 10, 2),
        ("20.4", t["mm"]["gate"], 1), ("21.1", t["mm"]["own"], 1), ("22.4", t["installed"], 1),
        ("1.3", t["installed"] - t["mm"]["own"], 1), ("0.81", t["over"](14), 2), ("0.92", t["alone"], 2),
        ("1.38", t["worst"], 2), ("2.1", t["extra"], 1), ("0.78", t["sheet_factor"], 2),
        ("0.84", t["over"](16) * t["fac"]["body"] * t["fac"]["third"], 2), ("436", t["sheet_kg"], 0),
        ("2.63", k["assay"], 2), ("3.11", k["inject"], 2), ("1.00", k["escort"], 2),
        ("1.71", k["position"], 2), ("0.29", k["release"], 2), ("8.74", b["per"]["bare"], 2),
        ("5.74", b["syringe"], 2), ("0.574", b["syringe"] / 10, 3), ("3.00", b["patient"], 2),
        ("3.57", b["per"]["shield"], 2), ("1.62", b["per"]["distance"], 2), ("1.36", b["per"]["all"], 2),
        ("0.311", sy, 3), ("1.05", b["per"]["all"] - sy, 2),
        ("15.75", b["year"]["bare"], 2), 
        ("6.44", b["year"]["shield"], 2), ("2.92", b["year"]["distance"], 2), ("2.45", b["year"]["all"], 2),
        ("1.4", b["year"]["all"] / b["share2"], 1), ("0.74", h["year"]["none"], 2), ("0.60", h["expected"]["none"], 2),
        ("0.062", h["year"]["narrow"], 3), ("0.028", h["year"]["sheets"], 3),
        ("0.023", h["expected"]["sheets"], 3), ("8.2", b["expected"]["bare"], 1), ("1.27", b["expected"]["all"], 2),
        ("1.57", b["flow"]["all"], 2), ("1.87", b["expected"]["all"] + h["expected"]["none"], 2),
        ("1.29", b["expected"]["all"] + h["expected"]["sheets"], 2), ("2.47", b["year"]["all"] + h["year"]["sheets"], 2),
        ("15.78", b["year"]["bare"] + h["year"]["sheets"], 2), ("0.71", h["year"]["none"] - h["year"]["sheets"], 2),
        ("0.03", h["year"]["narrow"] - h["year"]["sheets"], 2), ("0.092", h["at_wall"], 3),
        ("560", b["year"]["bare"] / h["year"]["sheets"], 0), ("87", b["year"]["all"] / h["year"]["sheets"], 0),
        ("31", 100 * w["lost"][w["Pb"]["narrow"]], 0), ("32", 100 * w["lost"][2.0], 0), ("1.04", t["over"](13), 2), ("0.081", h["clerk"]["sheets"], 3),
        ("3.19", b["year"]["all"] + h["year"]["none"], 2), ("2.6", c["l15"], 1), ("11", c["l168"], 0),
        ("0.018", wo["saved"]["sheet"], 3), ("27", wo["capital"]["sheet"], 0), ("9.31", wo["saved"]["shield"], 2),
        ("931", wo["year"]["shield"], 0), ("1.15", b["syringe"] / 5, 2),
        ("8.3", 0.8 * b["syringe"] * 1.75 * s["ek"], 1), ("4.7", wo["saved"]["assay first"], 1),
        ("0.47", wo["saved"]["assay last"], 2), ("0.263", k["assay"] / 10, 3), ("2.07", wo["saved"]["wall"], 2),
        ("207", wo["year"]["wall"], 0), ("0.25", gr["bedside, all"]["month"], 2),
        ("0.075", gr["office, no wall"]["month"], 3), ("0.0063", gr["office, narrow"]["month"], 4),
        ("0.0028", gr["office, sheets"]["month"], 4), ("1.42", gr["office, narrow"]["z"], 2),
        ("1.54", gr["office, sheets"]["z"], 2), ("-1.01", gr["office, no wall"]["z"], 2), ("0.84", gr["office, no wall"]["seen"], 2),
        ("0.08", gr["office, narrow"]["seen"], 2), ("0.06", gr["office, sheets"]["seen"], 2),
        ("0.38", gr["office, narrow"]["twelve"], 2), ("0.47", gr["office, sheets"]["twelve"], 2),
        ("0.54", gr["no dose"]["twelve"], 2), ("0.034", gr["office, sheets"]["year"], 3),
        ("0.113", g["wall"]["sheets"]["d"], 3), ("0.25", g["wall"]["narrow"]["d"], 2),
        ("0.99", g["wall"]["sheets"]["seen"], 2), ("0.145", b["s152"] * g["wall"]["sheets"]["d"], 3),
        ("0.14", g["wall"]["narrow"]["d"] - g["wall"]["sheets"]["d"], 2), ("4.9", g["apart"], 1),
        ("1.29", b["k3"], 2), ("2.97", b["strong"], 2), ("2.97", gr["bedside, all"]["year"], 2), ("1.28", b["s152"], 2),
        ("1.23", b["longer"], 2), ("1.23", dose.HSTAR, 2), ("0.81", t["fac"]["come"], 2),
        ("24", b["collective"] * wo["saved"]["shield"] / b["year"]["bare"], 0),
        ("0.66", (1.8 / 1.75 / s["ek"] - sy) / (b["per"]["all"] - sy), 2),
        ("0.074", h["at_wall"] * t["fac"]["come"], 3),
    ]
    text = io.open(os.path.join(CH, "_35-zz-ds5.qmd"), encoding="utf-8").read()
    for printed, now, d in says:
        assert printed == f"{now:.{d}f}", f"studio text says {printed}, programs {now}"
        assert re.search(r"(?<![\d.])" + re.escape(printed) + r"(?![\d]|\.\d)", text), f"{printed} not in the text"
    # words and rounded numbers that stand for a result
    assert 4.5 * 250 * t["fac"]["come"] == pytest.approx(910, rel=5e-3)
    assert 0.92 * 0.25 * 1750 == pytest.approx(400, rel=0.01)
    assert math.exp(c["t"] / 14) == pytest.approx(2e6, rel=0.05)
    assert 1 / h["trans"]["sheets"] == pytest.approx(26, abs=0.5)
    assert wo["capital"]["shield"] == pytest.approx(14300, rel=2e-3)
    assert wo["capital"]["wall"] == pytest.approx(3200, rel=0.01)
    assert 14 * t["sheet_kg"] == pytest.approx(6000, rel=0.03)
    assert b["k3"] * s["rate_1m"] == pytest.approx(27, abs=0.1)
    assert 1000 * (h["year"]["sheets"] - h["year"]["one more"]) == pytest.approx(6, abs=0.2)
    assert 33.63 * 4 * 0.621 == pytest.approx(84, abs=0.6)
    assert b["year"]["bare"] - b["year"]["all"] > 13
    assert len(re.findall(r"^\| [۱-۹] \|.*\|$", text[text.index("پرسش‌های باز.**"):text.index("tbl-ch35-ds5-open}")], re.M)) == 9


def test_fragments_and_labels():
    frags = glob.glob(os.path.join(CH, "_35-gen-ds5-*.qmd"))
    assert len(frags) == 3
    text = io.open(os.path.join(CH, "_35-zz-ds5.qmd"), encoding="utf-8").read()
    for f in frags:
        t = io.open(f, encoding="utf-8").read()
        assert "{#tbl-ch35-ds5-" in t and "نتیجه آموزشی — مقدار طراحی نیست" in t
        assert not re.search(r"[\x00-\x08\x0b-\x1f]", t)
        # a value and its unit in two math groups print in reversed order
        assert not re.search(r"\d\$ +\$\\mathrm", t)
        assert os.path.basename(f) in text
    for lab in ["zz-ds5", "zz-cdr5"] + [f"zz-t{i}" for i in range(1, 8)]:
        assert text.count(f"{{#sec-ch35-{lab}}}") == 1
