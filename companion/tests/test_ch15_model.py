"""Chapter 15 model tests (hand-checked values)."""
import math

import pytest

from homayoun.chapters import load

m = load(15, "model")


def test_telescoping_is_exact():
    ks = [1.16830, 1.02127, 1.00142]
    assert sum(m.chain(ks)) == pytest.approx(m.drho(ks[0], ks[-1]), abs=1e-15)
    assert m.drho(1.02127, 1.00142) == pytest.approx(-0.019408, abs=2e-6)


def test_blackness_limits():
    assert m.transmission_isotropic(0.0) == pytest.approx(1.0)
    assert m.a_anl(50.0) == pytest.approx(0.7104, rel=1e-6)
    assert m.a_marshak(50.0) == pytest.approx(2.0 / 3.0, rel=1e-6)
    # ANL Table 19, Ag-In-Cd group 5 (HEU): 0.7834 at tau = 7.2988 x 0.31
    assert m.a_anl(7.2988 * 0.31) == pytest.approx(0.7834, abs=6e-4)


def test_sheets():
    a, kinf, m2 = 60.0, 1.3, 50.0
    k0 = m.k_slab(a, kinf, m2)
    assert k0 == pytest.approx(1.3 / (1 + 50 * (math.pi / 60) ** 2))
    # sheets at a/3 and 2a/3 cut the slab into three equal pieces
    assert m.k_with_sheets(a, kinf, m2, [20, 40]) == pytest.approx(m.k_slab(20, kinf, m2))
    assert m.interaction_ratio(a, kinf, m2, 29, 31) < 1 < m.interaction_ratio(a, kinf, m2, 20, 40)


def test_sin2_active_and_cosine():
    assert m.active_fraction(0, 60, 8) == pytest.approx(0.0, abs=1e-12)
    assert m.active_fraction(60, 60, 8) == pytest.approx(1.0)
    assert m.active_fraction(30, 60, 8) == pytest.approx(0.5)
    assert m.chopped_cosine_mean(60, 8) == pytest.approx(0.7627, abs=1e-4)
    z = m.depth_for_fraction(0.25, 60, 8)
    assert m.active_fraction(z, 60, 8) == pytest.approx(0.25, abs=1e-9)


def test_heat_flux_and_equilibria():
    assert m.mean_heat_flux(1e7, 551, 6.3, 60) == pytest.approx(24.01, abs=0.01)
    assert m.hot_spot_factor(1.4, 1.5, 1.2) == pytest.approx(2.52)
    assert m.xenon_equilibrium(0.02725, 3.1e13, 6.8529e12) == pytest.approx(0.02232, abs=2e-5)
    assert m.samarium_equilibrium(0.0108163, 2.4298) == pytest.approx(0.004452, abs=1e-6)


def test_core_model_reproduces_ch11():
    """Same k as Chapter 11's own solver, rod absorber tuned to ANL's worth."""
    cores = load(15, "cores")
    cm = cores.benchmark_map()
    s = cores.solve(cm)
    assert s["k"] == pytest.approx(1.0582, abs=2e-4)
    ctrl = cores.control_positions(cm)
    assert cores.worth(cm, ctrl) == pytest.approx(-0.1447, abs=1e-3)


def test_benchmark_map_is_symmetric():
    """The trap is in the middle: 25 elements, 551 plates, four equal rods."""
    cores = load(15, "cores")
    cm = cores.benchmark_map()
    rows = cores.split(cm)
    assert [r[::-1] for r in rows] == rows and rows[::-1] == rows
    plates = elements = 0.0
    for tok in (t for r in rows for t in r if t not in "WGT"):
        w = 1.0 if tok.startswith("C") else cores.c11.token_width(tok)
        elements += w
        plates += cores.PLATES_CFE if tok.startswith("C") else w * cores.PLATES_SFE
    assert elements == 25 and plates == 551
    ctrl = cores.control_positions(cm)
    one = [cores.worth(cm, [c]) for c in ctrl]
    assert max(one) - min(one) < 1e-6
    # leaving one rod out costs more than a quarter of the bank
    three, four = cores.worth(cm, ctrl[1:]), cores.worth(cm, ctrl)
    assert 1 - three / four > 0.25


def test_sheet_formula_and_crossing():
    """W = -(pi^2 M^2/k_inf)(1/w^2 - 1/w0^2) against k of the pieces."""
    a, kinf, m2 = 60.0, 1.3, 50.0
    c = math.pi ** 2 * m2 / kinf
    for pos, w in (([30], 30.0), ([29, 31], 29.0), ([20, 40], 20.0)):
        exact = m.drho(m.k_slab(a, kinf, m2), m.k_with_sheets(a, kinf, m2, pos))
        assert exact == pytest.approx(-c * (1 / w ** 2 - 1 / a ** 2), rel=1e-9)
    s = 7.75
    assert m.interaction_ratio(a, kinf, m2, 30 - s / 2, 30 + s / 2) == pytest.approx(1.0, abs=2e-3)


def test_exponential_integral_recursion():
    """The hand route of sec-ch15-k-black gives the blackness parameter."""
    x, e1 = 2.263, 0.0342
    e2 = math.exp(-x) - x * e1
    e3 = (math.exp(-x) - x * e2) / 2
    e4 = (math.exp(-x) - x * e3) / 3
    assert 2 * e3 == pytest.approx(m.transmission_isotropic(x), abs=1e-3)
    assert 0.7104 * (1 + 3 * e4) / (1 - 2 * e3) == pytest.approx(m.a_anl(x), abs=2e-3)


def test_budget_balance():
    """The xenon row is its worth in the core, and it drops out of the cycle."""
    excess, heat, power, xenon, targets, rate = 5280, 345, 134, 3197, 7, 48.4
    burn = excess - heat - power - xenon - targets
    assert excess - xenon == 2083
    assert burn / rate == pytest.approx(33.0, abs=0.05)
    assert m.rho(1.02127) * 1e5 == pytest.approx(2083, abs=1)


def test_printed_xenon_numbers_follow_chapter_14():
    """The chapter prints the xenon worth that Chapter 14 publishes.  If that
    value changes, this test fails and names the files that still hold the old
    copy (budget, shutdown states, comparison of cores, hand-over table)."""
    from pathlib import Path

    c14 = load(15, "common").ch14()
    xe, share = round(c14["xe_core"] * 1e5), round(c14["xe"] * 1e5)
    root = Path(__file__).resolve().parents[2] / "chapters" / "15"
    excess = 2083 + xe
    want = {
        "_15-b-budget.qmd": [f"${excess}$", f"$-{xe}$", f"={share * 1e-5:.5f}",
                             f"${excess - 486}$", f"{excess * 1e-5 / 0.007275:.2f}$"],
        "_15-gen-budget.qmd": [f"$+{excess}$", f"$-{xe}$"],
        "_15-d-worth.qmd": [f"{excess * 1e-5:.4f}"],
        "_15-e-shutdown.qmd": [f"+{xe * 1e-5:.5f}"],
        "_15-h-cores.qmd": [f"+{xe * 1e-5:.4f}"],
        "_15-m-examples.qmd": [f"${excess}$"],
        "_15-n-examples.qmd": [f"{xe * 1e-5:.4f}$"],
        "_15-u-homayoun.qmd": [f"${excess}\\ ", f"$-{xe}\\ ", f"${share}$"],
        "_15-w2-summary.qmd": [f"${excess}$"],
    }
    missing = [(f, s) for f, ss in want.items() for s in ss
               if s not in (root / f).read_text(encoding="utf-8")]
    assert not missing


def test_xenon_worth_against_the_same_published_core():
    """CEA solved the benchmark core with and without xenon (TECDOC-233 p. 558);
    Chapter 14's worth must stay within 3 % of it.  In the 2D model the ratio of
    importances must equal the ratio worth/share of two full solutions."""
    c = load(15, "common")
    t = c.R("hrr_control15.cea_xenon_leu")
    worth = {s: 1 / b - 1 / a for s, (a, b) in t.items()}
    assert worth["BOL"] == pytest.approx(0.03255, abs=1e-5)
    assert worth["EOL"] == pytest.approx(0.03307, abs=1e-5)
    assert c.ch14()["xe_core"] / worth["BOL"] == pytest.approx(0.98, abs=0.02)
    out = "companion/ch15/expected/l_xenon2d.txt"
    ratio = c.read_kv(out, "importance of a thermal neutron absorbed by xenon")
    two = [l.split() for l in open(c.ROOT + "/" + out, encoding="utf-8") if l.startswith("rods out")]
    assert ratio == pytest.approx(float(two[0][-1]), abs=0.011)


def text(name):
    from pathlib import Path
    return (Path(__file__).resolve().parents[2] / "chapters" / "15" / name).read_text(encoding="utf-8")


def test_added_xenon_and_its_monte_carlo_follow_chapter_14():
    """Extra xenon after a stop (three-dimensional, rounded to 10 pcm) and the
    Monte Carlo of the equilibrium xenon, read from Chapter 14's own files."""
    import json
    c = load(15, "common")
    with open(c.ROOT + "/companion/ch14/expected/handover.json", encoding="utf-8") as fh:
        h = json.load(fh)
    s = text("_15-b-budget.qmd")
    three, one = (-1e5 * h[k]["value"] for k in ("xenon.peak.extra_worth_3d_bol",
                                                "xenon.peak.extra_worth_in_core_bol"))
    assert f"${round(three, -1):.0f}$ [pcm]" in s
    assert 100 * (1 - one / three) == pytest.approx(15, abs=0.5) and "پانزده درصد کمتر" in s
    mc = c.read_row("companion/ch14/expected/l_xemc.txt", "equilibrium")
    assert f"${mc[2]}\\pm{mc[3]}$" in s


def test_seven_centres():
    """Table 2-16 of TECDOC-233: the absolute k scatters, the loss per step
    much less; the prose prints the same numbers (and Chapter 16 too)."""
    lab = load(15, "laboratories")
    rows = lab.table()
    s = lab.summary(rows)
    k = dict(INTERATOM=1.0278, ANL=1.0213, EIR=1.0178, OSGAE=1.0320, CEA=1.0394, CNEA=1.0332, JAERI=1.0578)
    assert {r["lab"]: r["k"] for r in rows} == k
    spread = 1e5 * (1 / 1.0178 - 1 / 1.0578)
    assert spread == pytest.approx(3715, abs=1) and 1e5 * s["spread"] == pytest.approx(spread, abs=0.1)
    assert (round(s["days_min"]), round(s["days_max"])) == (29, 133)
    d = text("_15-i-design.qmd")
    assert "$3715$" in d and f"${1e5 * s['sd_rho']:.0f}$" in d and "$29$ تا $133$" in d
    # 25 days from the scatter of k against less than 2 from the burnup step
    assert 1e5 * s["sd_rho"] / 48.4 == pytest.approx(25.4, abs=0.1)
    assert (1946 - 1803) / 2 / 1874.5 < 0.05


def test_production_not_k_sets_the_worth_of_the_bank():
    """Ten per cent less production: worth 11 % larger at the same loss to the
    rods; the same k reached with more absorption leaves the worth alone."""
    c = load(15, "common")
    row = {}
    with open(c.ROOT + "/companion/ch15/expected/l_worthcause.txt", encoding="utf-8") as fh:
        for line in fh:
            for name in ("as it is", "production 10 % lower", "more absorption in fuel"):
                if line.startswith(name) and name not in row:
                    row[name] = [float(x) for x in line[len(name):].split()]
    less, more = row["production 10 % lower"], row["more absorption in fuel"]
    assert less[0] == more[0]                                # the same k without rods
    assert less[3] == pytest.approx(1 / 0.9, abs=2e-3)
    assert more[3] == pytest.approx(1.0, abs=0.02)


def test_monte_carlo_of_the_rods():
    """Worths rebuilt here from the seven k of the result file; the printed
    ratios with their standard errors must be in the text."""
    mc = load(15, "montecarlo")
    val, hist = mc.with_errors()
    k = dict(out=1.05293, four=0.92980, one=1.02739, three=0.96841, al=1.05879)
    w = {n: 1 / v - 1 / k["out"] for n, v in k.items()}
    assert hist == 20_000_000
    assert val["four rods, water trap"][0] == pytest.approx(w["four"], abs=1e-9)
    assert val["three / four"][0] == pytest.approx(w["three"] / w["four"], abs=1e-9)
    assert -1e5 * w["al"] == pytest.approx(526, abs=1)
    err = 1e5 * math.hypot(0.00035 / 1.05293 ** 2, 0.00035 / 1.05879 ** 2)
    assert val["trap change alone, pcm"][1] == pytest.approx(err, abs=0.5)
    v, s = val["three / four"]
    assert f"${v:.3f}\\pm{s:.3f}$" in text("_15-v-tools.qmd") + text("_15-gen-montecarlo.qmd")
    v, s = val["trap change alone, pcm"]
    assert f"${v:.0f}\\pm{s:.0f}$" in text("_15-b-budget.qmd")


def test_published_sums_of_the_book_and_of_the_hand_over():
    """Six fields, text fields not empty, tag one of the four letters; the
    budget closes; the hand-over agrees with the printed outputs."""
    import json
    c = load(15, "common")
    with open(c.ROOT + "/companion/ch15/expected/handover.json", encoding="utf-8") as fh:
        h = json.load(fh)
    for name, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, name
        assert v["tag"] in ("a", "b", "c", "m"), name
        assert v["note"] and v["source"] and v["retrieved"], name
    x = {k: v["value"] for k, v in h.items()}
    parts = [v for k, v in x.items() if k.startswith("budget.reduction.")]
    assert len(parts) == 5 and sum(parts) == pytest.approx(x["budget.excess_cold_clean"], abs=1e-12)
    assert x["cycle.hot_days.anl_reference"] == pytest.approx(x["laboratory.ANL.hot_days"], abs=0.2)
    rods = "companion/ch15/expected/l_rods.txt"
    for key, lab in (("four", "ABCD"), ("three", "BCD"), ("one_alone", "A")):
        assert x[f"rods.{key}.model"] == pytest.approx(-float(c.read_row(rods, lab)[1]), abs=6e-6)
    top = c.read_row("companion/ch15/expected/l_powermap.txt", "r3c3")
    assert [x[f"peaking.above_trap.{k}"] for k in ("radial", "local", "radial_local")] == pytest.approx(
        [float(t) for t in top[4:7]], abs=6e-4)
    assert x["shutdown.one_rod_out"] == pytest.approx(-0.0378, abs=1e-4)


def test_no_retired_wording_or_number():
    """Two cores were once taken for two calculations (33 +- 5 days)."""
    import glob
    c = load(15, "common")
    for p in glob.glob(c.ROOT + "/chapters/15/*.qmd"):
        with open(p, encoding="utf-8") as fh:
            s = fh.read()
        for old in ("33\\pm5", "شار تله شار", "مؤسسه", "خطای استاندارد", "هدف سنگین", "قلب کوچک محک"):
            assert old not in s, (p, old)
