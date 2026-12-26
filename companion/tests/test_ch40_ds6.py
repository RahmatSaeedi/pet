"""Design studio DS-VI (chapter 6 of the teaching report): hand-checked tests.

The studio follows one event, the loss of the grid, through Chapters 36 to 40.
These tests check by hand arithmetic the relations it teaches, and that the
numbers typed in its text are the numbers the programs give now. Nothing here
writes a file.
"""
import io
import math
import os
import re

import pytest

from homayoun.chapters import load

pie = load(40, "ds6_pie")
ana = load(40, "ds6_analysis")
sar = load(40, "ds6_sar")
lib = load(40, "ds6_lib")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CH = os.path.join(ROOT, "chapters", "40")


def read(name):
    with io.open(os.path.join(CH, name), encoding="utf-8") as fh:
        return fh.read()


@pytest.fixture(scope="module")
def v():
    return dict(f=pie.frequencies(), c=pie.coverage(), k=ana.clock(), p=ana.pool(),
                s=ana.states(), o=ana.routes(), x=ana.earliest(), ch=sar.chain(), rows=sar.rows())


def test_coverage_has_no_single_value(v):
    c = v["c"]
    assert c["events"] == pytest.approx(1 / 26)
    assert c["freq"] == pytest.approx(1 / 1.4111, rel=1e-4)
    # only the frequency of this event is changed; the other 25 stay
    assert c["freq38"] == pytest.approx(0.2 / (1.4111 - 0.8), rel=1e-4)
    assert c["freq36"] == pytest.approx(0.1 / (1.4111 - 0.9), rel=1e-4)
    assert c["events"] < c["freq36"] < c["freq38"] < c["freq"]


def test_poisson_and_plant_state(v):
    for f, mean, one in ((37, 40, 0.632), (38, 8, 0.181), (36, 4, 0.095)):
        x = v["f"][f]
        assert x["mean"] == pytest.approx(mean) and x["one_year"] == pytest.approx(one, abs=5e-4)
        assert x["state"] == "AOO"
    assert pie.event()["state2"] == "DBA"
    assert pie.plant_state(v["s"]["two37"]) == "AOO"       # row 4 with f = 1 changes the state


def test_pool_by_hand(v):
    p = v["p"]
    assert p["E"] == pytest.approx(198.6e3 * 4.18e3 * 62, rel=2e-3)
    assert p["again"] == pytest.approx(p["full"], rel=1e-6)   # the studio's route gives the key
    assert p["constant"] < p["full"] < p["eq"] < p["one"]     # constant power is a lower bound
    r = p["row"]
    day = lambda n: 30 + (p["E"] - r[n]["E30"]) / r[n]["P30"] / 86400  # noqa: E731
    assert day("eq") == pytest.approx(p["eq"], rel=0.02)
    assert day("full") == pytest.approx(p["full"], rel=0.02)
    assert day("one") < 0.65 * p["one"]                       # the long step fails, on the low side
    # the balance at the maximum: heat in = heat out
    for n in r:
        ua, tmax, t = r[n]["loss"]
        kind = "one" if n == "one" else "eq"
        q = float(ana.ch(36, "l_e_dec").core_ratio(t, kind)[0]) * 1e7 + (p["rack"] if n == "full" else 0)
        assert ua * (tmax - p["T0"]) == pytest.approx(q, rel=5e-3)
        assert tmax < 100
    assert p["at power"] == pytest.approx(62 / 43.4, rel=2e-3)
    assert v["k"]["trip"] == pytest.approx(14.8 * (1 / 0.85 - 1), rel=5e-3)


def test_heat_on_the_hottest_day_is_read_not_undone(v):
    p = v["p"]
    d = ana.ch(36, "l_e_dec")
    ua, tmax, t = p["row"]["full"]["loss"]
    assert p["P hottest"] == pytest.approx(float(d.core_ratio(t, "eq")[0]) * 1e7 + p["rack"])
    assert p["P hottest"] / ua == pytest.approx(tmax - p["T0"], rel=5e-3)     # heat in = heat out
    with io.open(os.path.join(ROOT, "companion", "ch40", "ds6_sar.py"), encoding="utf-8") as fh:
        assert 'k["UA"] * (' not in fh.read()
    # evaporation: energy lost in 30 d = 60.3 GJ less what is still in the water
    assert 0.6 < p["evap_m"] < 60.26 / 51.9


def test_claim_stands_below_everything_we_know(v):
    """Cs-134 by hand: 1.72 MeV per decay, the activity of Chapter 32 for one
    element, 194 elements of 0 to 10 years; then dt = dE / P at the end."""
    x, p = v["x"], v["p"]
    lam = math.log(2) / 2.065
    mean = (1 - math.exp(-10 * lam)) / (10 * lam)
    for q, act in (("low", 8.079e12), ("high", 1.627e13)):
        w = act * 1.7185e6 * 1.602e-19
        assert x["cs"][q]["rack"] == pytest.approx(194 * w * mean, rel=0.01)
        assert 0.2 < x["cs"][q]["core"] / (551 / 23 * w) < 0.6
        shift = x["cs"][q]["all"] * x["book"] / p["P100"]
        assert x["book"] - x["book_cs"][q] == pytest.approx(shift, rel=0.03)
    assert x["book"] == pytest.approx(p["full"], rel=1e-6)
    assert x["second"] == pytest.approx(23.3, abs=0.05)
    lowest = min(list(x["second_cs"].values()) + list(x["book_cs"].values()))
    assert ana.CLAIM < lowest < 23                             # 23 would already be too long
    assert x["book"] - lowest == pytest.approx(0.7, abs=0.05)


def test_the_two_hour_window(v):
    """The factor 31 belongs to two hours. exp(-w/4) is the only thing changed."""
    s = v["s"]
    w = s["window"]
    assert w[2.0]["q2"] == pytest.approx(s["q2_power"], rel=1e-3)      # own event, same number
    for h in w:
        cut = math.exp(-h / 4) * 0.0337 * 0.00119
        assert w[h]["cut"] == pytest.approx(cut, rel=5e-3)
        assert w[h]["q2"] == pytest.approx(s["q2"] + cut, rel=0.02)
        assert w[h]["LHx"] == pytest.approx(1 - s["share"] + s["share"] * w[h]["q2x"], rel=1e-3)
    grid = s["LH_f37"] / s["LH"]
    assert w[2.0]["LHx"] > grid > w[12.0]["LHx"]               # the answer of 4 (d) turns round
    assert s["hand"][90.0]["q2x"] == pytest.approx(1)
    assert s["hand"][30.0]["q2x"] == pytest.approx(7.8, abs=0.05)
    assert s["closed"] == pytest.approx(0.297 + 0.125, abs=2e-3)       # two rows of tbl-ch38-cuts
    assert s["closed_power"] == pytest.approx(0.014, abs=5e-4)


def test_end_states_conserve_the_initiator(v):
    s = v["s"]
    assert s["ut"] + s["lh"] + s["ok"] == pytest.approx(s["f"], rel=1e-12)
    assert s["cut"] == pytest.approx(0.607 * 0.0337 * 0.00119, rel=5e-3)
    assert s["q2_power"] == pytest.approx(s["q2"] + s["cut"], rel=0.01)
    a, b = s["q2_power"] / s["q2"], s["LH_power"] / s["LH"]
    assert b == pytest.approx(1 - s["share"] + s["share"] * a, rel=1e-3)   # why 31 becomes 13
    assert b > s["LH_f37"] / s["LH"] > 1                       # a line in the tree against a frequency
    assert 0.9 < s["q2_long"] / s["q2"] < 1                    # the long window alone changes little


def test_routes_say_what_filter_and_height_do(v):
    """A filter holds iodine back and lets noble gas through. So the change of
    route multiplies every iodine dose by release ratio x dilution ratio, and
    leaves the cloud kerma nearly where it was."""
    o = v["o"]
    r = o["ratio"]
    assert r["Q"] == pytest.approx(o["isolated"]["out"] / o["vented"]["out"])
    assert o["vented"]["out"] == pytest.approx(0.05, rel=0.01)          # 5 % passes the filter
    assert r["dose"] == pytest.approx(r["Q"] * r["chi"])
    # short-lived iodines decay in the slow leak: the sums stay below I-131 alone
    assert 0.8 * r["dose"] < r["thyroid_inhalation"] < r["dose"]
    assert 0.8 * r["dose"] < r["effective_inhalation"] < r["dose"]
    assert r["noble"] < 1 < r["cloud_kerma"] < 2
    # which pathway is larger turns round with the route
    assert o["vented"]["cloud_kerma"] > 20 * o["vented"]["effective_inhalation"]
    assert o["isolated"]["effective_inhalation"] > 5 * o["isolated"]["cloud_kerma"]
    # RC2 over RC1 for iodine is the ratio of the halogen release fractions
    fr = lib.R("source_term.release_fraction")
    assert o["cat"]["thyroid_inhalation"] == pytest.approx(fr["RC2"]["halogen"] / fr["RC1"]["halogen"], rel=1e-6)


def test_chain_and_empty_leaves(v):
    c = v["ch"]
    assert (c["n"], c["empty"]) == (4, 3)
    assert c["product"] == pytest.approx(0.95 ** 4) and c["bound"] == pytest.approx(0.80)
    w = sar.narrow()                                           # claim on the mean temperature
    assert (w["n"], w["empty"]) == (3, 2)
    assert c["bound"] < c["product"] < c["weakest"]


def test_ledger_rows(v):
    rs = v["rows"]
    kinds = [x["kind"] for x in rs]
    assert len(rs) == 10 and [kinds.count(k) for k in ("basis", "definition", "open", "none")] == [4, 4, 1, 1]
    assert (rs[4]["key"], rs[4]["kind"]) == ("volume", "definition")   # Chapter 48 points at row 5
    assert [i + 1 for i, x in enumerate(rs) if x["tested"]] == [3, 4, 6, 7]
    assert rs[9]["key"] == "hand" and rs[9]["kind"] == "open"
    assert v["p"]["V prism"] - v["p"]["V"] == pytest.approx(40)
    assert v["s"]["two"] / 1e-3 == pytest.approx(0.2 * 33.7, rel=2e-3)  # two factors, two directions
    s = v["s"]
    assert s["two37"] / 1e-3 > s["two"] / 1e-3 > 1              # making f equal makes row 4 worse


def test_no_program_reads_printed_rows():
    for name in ("ds6_pie", "ds6_analysis", "ds6_sar"):
        with io.open(os.path.join(ROOT, "companion", "ch40", name + ".py"), encoding="utf-8") as fh:
            src = fh.read()
        assert "read_rows" not in src and "read_kv" not in src


def test_fragments_are_current(v):
    import json
    assert json.dumps(sar.rows(), ensure_ascii=False) == json.dumps(v["rows"], ensure_ascii=False)
    led = read("_40-gen-ds6-ledger.qmd")
    for x in v["rows"]:
        assert x["two"] in led and x["why"] in led
    inp = read("_40-gen-ds6-inputs.qmd")
    for _, name, value, src in sar.inputs():
        assert f"| {name} | {value} | {src} |" in inp
    cdr = read("_40-gen-ds6-cdr.qmd")
    for row in sar.cdr():
        assert " | ".join(row) in cdr


def test_numbers_typed_in_the_text(v):
    t = read("_40-zz-ds6.qmd")
    p, s, o, k, c, x_ = v["p"], v["s"], v["o"], v["k"], v["c"], v["x"]

    def has(x, spec, times=1):
        n = f"{x:{spec}}"
        hits = len(re.findall(r"(?<![\d.])" + re.escape(n) + r"(?![\d]|\.\d)", t))
        assert hits >= times, (n, hits)

    def sci(x, d):
        m, e = f"{x:.{d}e}".split("e")
        n = m + "\\times10^{" + str(int(e)) + "}"
        assert n in t, n
    for x, spec in ((p["full"], ".1f"), (p["eq"], ".1f"), (p["one"], ".0f"), (p["E"] / 1e9, ".1f"),
                    (p["M"] / 1e3, ".1f"), (p["constant"], ".1f"), (p["at power"], ".2f"),
                    (p["water-10%"], ".1f"), (p["start"][50.0], ".1f"), (p["C"] / 1e9, ".2f"),
                    (k["trip"], ".1f"), (k["tau"], ".1f"), (k["reversal"], ".0f"), (k["peak2"], ".1f"),
                    (p["row"]["full"]["E1"] / p["C"], ".0f"), (p["P hottest"] / 1e3, ".1f"),
                    (p["P100"] / 1e3, ".1f"), (p["evap_m"], ".1f"), (100 * c["freq36"], ".0f"),
                    (x_["second"], ".1f"), (min(x_["second_cs"].values()), ".1f"), (ana.CLAIM, "d"),
                    (x_["cs"]["high"]["all"] / 1e3, ".2f"), (s["window"][12.0]["q2x"], ".1f"),
                    (s["window"][12.0]["norec"], ".3f"), (100 * s["closed"], ".0f"),
                    (100 * s["closed_power"], ".1f"), (s["hand"][30.0]["hep"], ".2f"),
                    (s["hand"][30.0]["q2x"], ".0f"), (s["two"] / 1e-3, ".1f"), (s["two37"] / 1e-3, ".0f"),
                    (0.95 ** 6, ".2f"), (p["row"]["full"]["loss"][1], ".0f"),
                    (100 * c["events"], ".1f"), (100 * c["freq"], ".0f"), (100 * c["freq38"], ".0f"),
                    (s["q2_power"] / s["q2"], ".0f"), (s["LH_power"] / s["LH"], ".0f"),
                    (s["LH_f37"] / s["LH"], ".1f"), (100 * s["share"], ".0f"), (s["ok"], ".5f"),
                    (o["ratio"]["Q"], ".1f"), (o["ratio"]["chi"], ".0f"),
                    (o["ratio"]["effective_inhalation"], ".0f"), (o["ratio"]["thyroid_inhalation"], ".0f"),
                    (o["ratio"]["cloud_kerma"], ".2f"),
                    (o["vented"]["out"], ".4f"), (o["isolated"]["out"], ".3f"),
                    (o["vented"]["intake"], ".1f"), (o["vented"]["dose"] * 1e6, ".2f"),
                    (o["isolated"]["dose"] * 1e6, ".0f"), (o["vented"]["effective_inhalation"] * 1e6, ".2f"),
                    (o["isolated"]["effective_inhalation"] * 1e6, ".0f"),
                    (o["vented"]["cloud_kerma"] * 1e6, ".1f"), (o["isolated"]["cloud_kerma"] * 1e6, ".1f"),
                    (o["vented"]["thyroid_inhalation"] * 1e6, ".1f")):
        has(x, spec)
    for x, d in ((s["ut"], 1), (s["lh"], 1), (s["cut"], 1), (s["q2_power"], 1), (s["lh_power"], 1),
                 (s["LH_power"], 1), (s["LH"], 1), (s["lh_f37"], 1), (s["LH_f37"], 2),
                 (s["window"][12.0]["cut"], 1), (s["window"][12.0]["q2"], 1),
                 (s["window"][12.0]["lh"], 1), (s["window"][12.0]["LH"], 1),
                 (o["hall"], 1), (o["vented"]["Q"], 1), (o["isolated"]["Q"], 1)):
        sci(x, d)
    # which pathway leads, and by how much
    has(int(o["vented"]["cloud_kerma"] / o["vented"]["effective_inhalation"]), "d")   # "more than 27"
    has(o["isolated"]["effective_inhalation"] / o["isolated"]["cloud_kerma"], ".0f")
    # iodine after the days of the pool, and UT against LH of the same event
    has(100 * math.exp(-math.log(2) * p["full"] / 8.02), ".0f")
    assert s["ut_over_lh"] == pytest.approx(160, rel=0.01) and "$160$" in t


def test_text_makes_no_verdict_and_keeps_labels():
    t = read("_40-zz-ds6.qmd")
    body = re.sub(r"<!--.*?-->", "", t, flags=re.S)
    assert not re.search(r"\b[AUD]-\d{3}", body)
    for anchor in ["", "-lead", "-cdr6", "-tools"] + [f"-t{i}" for i in range(1, 9)]:
        assert "{#sec-ch40-zz-" + ("ds6" if not anchor else anchor[1:]) + "}" in t
    for bad in ("افت جریان", "تأخیر خاموشی", "[RC1]{.ltr} (شکاف)", "1902", "کافی نیست"):
        assert bad not in body
