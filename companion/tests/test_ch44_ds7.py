"""Design studio DS-VII (chapter 7 of the teaching report): hand-checked tests.

Which choices of the site and campus concept change when one input changes. Hand arithmetic of
the relations the studio teaches, and the numbers typed in its text against what the programs
give now. Nothing here writes a file.
"""
import glob
import io
import math
import os
import re

import numpy as np
import pytest

from homayoun import data
from homayoun.chapters import load

lib = load(44, "ds7_lib")
import sys  # noqa: E402
sys.modules.setdefault("ds7_lib", lib)
cdr = load(44, "ds7_cdr")
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
CH = os.path.join(ROOT, "chapters", "44")


def read(name):
    with io.open(os.path.join(CH, name), encoding="utf-8") as fh:
        return fh.read()


def test_lead_is_a_straight_line_in_the_weight():
    w = lib.cells()[2]
    a, b, _ = lib.top()
    U = lib.rank()[2]
    dd = U[a] - U[b]
    lead = float(w @ dd)
    assert lead == pytest.approx(0.0168, abs=5e-5)
    for i, side in ((0, 1), (1, 0), (3, 1), (4, 1)):
        m = (lead - w[i] * dd[i]) / (1 - w[i])
        assert m / (m - dd[i]) == pytest.approx(lib.weight_turn(i)[side], abs=1e-9)
    assert lib.weight_turn(2) == (0.0, 1.0)
    # the hand values of the sheet, from three-digit differences
    m = (0.0169 - 0.1473) / 0.75
    assert m / (m - 0.589) == pytest.approx(0.228, abs=5e-4)


def test_changed_weights_and_data():
    w = lib.cells()[2]
    a, b, c = lib.top()
    want = {(0, 1.5), (1, 0.9), (1, 0.75), (1, 0.5), (3, 1.5), (4, 1.25), (4, 1.5)}
    assert {(i, f) for i, f, _ in lib.weight_steps()} == want
    # the rule of task 1 by hand: weight i is f times itself, the others share 1 - f w_i
    U = lib.rank()[2]
    hand = set()
    for i in range(5):
        for f in lib.factors():
            y = w * (1 - f * w[i]) / (1 - w[i])
            y[i] = f * w[i]
            assert y.sum() == pytest.approx(1) and y[i] / w[i] == pytest.approx(f)
            if (U @ y).argmax() != lib.rank()[0][0] and lib.rank(w=y)[0][0] != a:
                hand.add((i, f))
    assert hand == want
    # the old way (multiply, then divide by the sum) misses two of them
    old = {(i, f) for i in range(5) for f in lib.factors() if lib.rank(w=[w[k] * (f if k == i else 1) for k in range(5)])[0][0] != a}
    assert want - old == {(0, 1.5), (1, 0.9)}
    t = lib.datum_turn(0, a, 1)
    assert t[0] == pytest.approx(0.062, abs=1e-3) and t[1] == pytest.approx(0.234, abs=5e-4) and t[2] == b
    assert 0.0168 / 0.30 * (0.4453 - 0.2018) == pytest.approx(t[1] - lib.cells()[1][a, 0], abs=1e-4)
    assert all(lib.common_pga(k / 100)[0] == a for k in range(70, 131))
    assert all(lib.river_up(k / 20)["first"] == a for k in range(0, 93))
    assert lib.river_up(1.90)["two_in"] and not lib.river_up(1.91)["two_in"]
    x = w * (1 - 0.93 * w[1] - 1.11 * w[4]) / (1 - w[1] - w[4])
    x[1], x[4] = 0.93 * w[1], 1.11 * w[4]
    assert x.sum() == pytest.approx(1) and lib.rank(w=x)[0][0] == b
    for i, f in ((1, 0.93), (4, 1.11)):
        assert lib.rank(w=lib.stepped(i, f))[0][0] == a


def test_limits_margin_road_and_changes_together():
    a, b, c = lib.top()
    v, x, k = lib.limit_turn("pga")
    assert (round(v, 3), round(x, 2), k) == (0.345, -0.23, b)
    v, x, k = lib.limit_turn("margin")
    assert (round(v, 2), k) == (1.11, b)
    m, r = lib.datum_turn(1, a, -1), lib.datum_turn(4, a, 1)
    assert (round(m[0], 2), m[2]) == (-0.09, c) and (round(r[0], 2), r[2]) == (0.12, b)
    assert lib.common_pga(1.31)[0] == b and all(lib.common_pga(k / 100, True)[0] == a for k in range(110, 151))
    assert lib.corners() == 6
    assert [round(100 * lib.flood_to(j)) for j in (0, 2, 3, 4)] == [10, 12, 7, 6]
    assert 100 * lib.pga_with_flood(0.93) == pytest.approx(1.3, abs=0.05)
    F = lib.cells()[1]
    assert F[a, 1] - 2.61 == pytest.approx(4.00, abs=5e-3) and F[c, 1] - 2.61 == pytest.approx(2.79, abs=5e-3)


def test_width_of_the_draws_decides_the_share():
    s = [lib.draws(k)[0] for k in (10, 50, 1000)]
    assert [round(100 * v) for v in s] == [53, 62, 92]
    sd = [lib.draws(k)[2] for k in (10, 1000)]
    assert (round(sd[0].min(), 2), round(sd[0].max(), 2), round(sd[1].min(), 2), round(sd[1].max(), 2)) == (0.46, 0.91, 0.05, 0.10)


def test_what_ten_per_cent_is_worth():
    h = lib.handed()
    assert h["slope"] == pytest.approx(1.3964 / 0.398, abs=0.02)
    assert h["scale"] == pytest.approx((8.8789 - 6.4306) / math.log(100), rel=2e-3)
    g, z = lib.frequency_factor(0.10)
    assert (round(g, 1), round(z, 1)) == (1.4, 5.3)
    assert h["truth"] - h["z1e4"] == pytest.approx(2.61, abs=5e-3)
    assert h["gust"] == pytest.approx(46.5, abs=0.05)


def test_only_the_curve_changes_the_capacity_ratio():
    c42, c41 = lib.capacity_ratio()
    assert c41 == pytest.approx(lib.val(41, "seismic.capacity_over_design.beta_0p4"), rel=1e-9)
    assert c42 == pytest.approx(2.39, abs=5e-3) and c41 / c42 == pytest.approx(1.28, abs=5e-3)


def test_land():
    x = lib.land()
    assert x["site"] == pytest.approx(x["eta"], rel=1e-6) and x["grid"] == 9 * 60 ** 2
    assert x["turn"] == pytest.approx(32400 / 12027, abs=1e-3)
    assert x["foot"]["T"] + 5 * x["add"] == pytest.approx(3400) and x["site"] / (x["F"] + 1400) == pytest.approx(3.14, abs=5e-3)
    assert x["no_reactor"] == pytest.approx(33645, abs=5) and 1 - 32400 / x["no_reactor"] == pytest.approx(0.037, abs=1e-3)
    assert math.sqrt(x["two"] / 9) == pytest.approx(52, abs=0.2) and x["two"] < x["grid"]


def test_prices_and_zoning():
    P, J, N = lib.zoned()
    s = lib.price_steps(J, N)
    assert [round(q, 2) for q, _ in s] == [0.0, 0.03, 4.96, 6.61, 6.80]
    # brute force over prices agrees with the step list
    for q in np.linspace(0, 20, 401):
        k = [i for p, i in s if p <= q + 1e-12][-1]
        assert J[k] + q * N[k] == pytest.approx((J + q * N).min(), abs=1e-6)
    assert 100 * lib.zoning_price(0) == pytest.approx(0.2, abs=0.01) and lib.zoning_price(10) == pytest.approx(1423.0 / 1351.7 - 1, abs=1e-4)
    first = {q: int(np.argmin(J + q * N)) for q in (4.5, 5, 6.25, 7.5, 9, 15)}
    z = [i for _, i in s]
    assert (first[4.5], first[5], first[6.25], first[7.5], first[15]) == (z[1], z[2], z[2], z[4], z[4])


def test_relations_survive_and_drawings_do_not():
    P, J, N = lib.zoned()
    assert (lib.order_scores()[0] == N).all()
    o = lib.by_order(10.0)
    assert (o["same"], o["kinds"], o["n"]) == (105, 23, 720)
    rel = lib.relations(P)
    for q in (5.0, 10.0):
        ks = [r[2] for r in lib.by_weight(q)] + [r[2] for r in lib.by_conflict(q)] + lib.by_trip(q) + [lib.no_reactor(q)]
        assert rel["TA"][ks].all() and rel["Pmid"][ks].all()
        assert len(set(ks)) > 1
    sh = [lib.by_order(q)["share"] for q in data.reg("ds7.layout_price")["q_list"]]
    assert all(v["TA"] == 1 and v["Pmid"] > 0.985 for v in sh)
    assert min(v["RP"] for v in sh) == pytest.approx(0.80, abs=5e-3) and max(v["RP"] for v in sh) < 0.985


def _milp(perm):
    """Lowest N_x of one layout as an integer programme: another way than ds7_streets."""
    from scipy.optimize import Bounds, LinearConstraint, milp
    st = load(44, "ds7_streets")
    m, tab, pop, k = st.setup()
    at = [int(v) for v in perm] + [9, 10]
    trips = [(f, tab[at[i], at[j]]) for f, i, j, _ in m.flow_pairs()]
    segs = [e for e in range(len(pop).bit_length() - 1)]
    fl = list(m.FLOWS)
    n = 0
    paths = []
    for f, ps in trips:
        paths.append((f, ps, n))
        n += len(ps)
    u = {(f, e): n + i for i, (f, e) in enumerate((f, e) for f in fl for e in segs)}
    n += len(u)
    pairs = [(f, g) for i, f in enumerate(fl) for g in fl[i + 1:] if k[f, g]]
    z = {(f, g, e): n + i for i, (f, g, e) in enumerate((f, g, e) for f, g in pairs for e in segs)}
    n += len(z)
    A, lo = [], []
    for f, ps, s in paths:
        row = np.zeros(n)
        row[s:s + len(ps)] = 1
        A.append(row)
        lo.append(1)
        for e in segs:
            row = np.zeros(n)
            row[u[f, e]] = 1
            for i, p in enumerate(ps):
                row[s + i] -= (int(p) >> e) & 1
            A.append(row)
            lo.append(0)
    cost = np.zeros(n)
    for (f, g, e), i in z.items():
        cost[i] = k[f, g] * pop[1 << e]
        row = np.zeros(n)
        row[i], row[u[f, e]], row[u[g, e]] = 1, -1, -1
        A.append(row)
        lo.append(-1)
    s = milp(cost, constraints=LinearConstraint(np.array(A), np.array(lo), np.inf), integrality=np.ones(n), bounds=Bounds(0, 1))
    return s.fun


def test_best_streets_against_an_integer_programme():
    P, J, N = lib.zoned()
    B = lib.best_streets()
    z5 = lib.price_steps(J, N)[-1][1]
    assert (B["designer"], B["zoned"][z5], B["zoned"][int(np.argmin(J))]) == (41, 45, 46)
    assert (B["zoned"] <= N).all()
    assert _milp(lib.layouts()["B"]) == pytest.approx(41)
    for i in (z5, int(np.argmin(J)), 100, 500, 800):
        assert _milp(P[i]) == pytest.approx(B["zoned"][i]), i


def test_relations_with_the_best_streets():
    P, J, _ = lib.zoned()
    rel, B = lib.relations(P), lib.best_streets()
    w = {q / 10: lib.best_winner(q / 10) for q in range(0, 401)}
    assert all(rel["TA"][k] for k in w.values())
    assert [q for q, k in w.items() if not rel["Pmid"][k]] == [q / 10 for q in range(121, 233)]
    assert max(lib.relation_price(q, "Pmid") for q in w) == pytest.approx(0.010, abs=1e-3)
    ta = [-100 * lib.relation_price(q, "TA") for q in w]
    assert min(ta) == pytest.approx(6.8, abs=0.06) and max(ta) == pytest.approx(14.5, abs=0.06)
    assert not rel["RP"][w[10.0]] and not rel["RP"][w[22.0]] and rel["RP"][w[5.0]]
    assert 100 * B["zoning_price"][10] == pytest.approx(3.3, abs=0.05)


def test_loss_of_a_kept_layout_and_the_designer():
    x = lib.kept_loss(10.0)
    assert len(x) == 720 and 0.025 < np.median(x) < 0.03 and x.max() == pytest.approx(0.106, abs=1e-3)
    assert lib.designer_beaten() == 720
    op = lib.best_streets()["order_prices"]
    assert len(op) == 720 and op[0] == pytest.approx(lib.zoning_price(10), abs=1e-5)


def test_stored_causes():
    import json
    with io.open(os.path.join(ROOT, "companion", "ch44", "expected", "ds7_causes.json"), encoding="utf-8") as fh:
        c = json.load(fh)["10"]
    assert c["no_AT"]["TA"] == 1 and round(c["no_gate"]["TA"], 2) == 0.25 and round(c["no_PLW"]["Pmid"], 2) == 0.38


def test_what_each_growth_way_needs():
    assert lib.place_limit(0.15) == pytest.approx(0.4275, abs=1e-3) and lib.place_limit(0.30) == pytest.approx(0.185, abs=1e-3)
    n = lib.never()
    assert n["retrofit"] == n["modular"] == 0 and n["provision"] == pytest.approx(0.282, abs=1e-3)
    assert all(lib.with_never(p / 100)["modular"] <= lib.with_never(p / 100)["retrofit"] for p in range(100))
    assert lib.closure_turn() == pytest.approx(0.311, abs=1e-3)
    assert 1e6 * lib.place_limit(0.15) / 1400 / 4200 == pytest.approx(0.07, abs=5e-3)


def test_route():
    t = lib.route()
    assert t["yw_turn"] == pytest.approx(1.046, abs=5e-4) and t["yL_turn"] == pytest.approx(2.291, abs=5e-4)
    assert t["yoke"] == pytest.approx(lib.val(44, "route.min_corridor_m"), rel=1e-9)
    assert t["c_turn"] == pytest.approx((2 * math.sqrt(2) * 1.8 - 4.6) / 6, abs=1e-9)
    assert t["t_turn"] == pytest.approx(2.20) and t["t_turn"] / t["t"] - 1 == pytest.approx(0.084, abs=1e-3)
    assert t["need"](1.25 * t["t"], t["pw"], t["c"]) == pytest.approx(1.96, abs=5e-3)


def test_growth_order():
    g = lib.growth()
    for k, n in (("retrofit", "retrofit"), ("provision", "provision"), ("modular", "modular")):
        assert g[k] == pytest.approx(lib.val(43, "expansion.expected_pv." + n), rel=1e-9)
    T = lib.growth_tests()
    assert len(T) == 54 and all(r[2] for r in T)
    lead = {}
    for s in ("low", "base", "high"):
        e = lib.growth(probs={s: 1.0})
        assert e["modular"] < e["provision"] < e["retrofit"]
        lead[s] = e["provision"] - e["modular"]
    assert (round(lead["base"], 2), round(lead["high"], 2)) == (0.07, 1.41)
    assert lib.surcharge_turn() == pytest.approx(0.41, abs=5e-3) and lib.disruption_turn() == pytest.approx(0.175, abs=1e-3)
    assert lib.rework()["concept"] == pytest.approx(8.4)


def test_fragments_are_current():
    for name, fn in cdr.FRAGMENTS.items():
        assert read(f"_44-gen-ds7-{name}.qmd") == fn(), name
    on_disk = {os.path.basename(p)[12:-4] for p in glob.glob(os.path.join(CH, "_44-gen-ds7-*.qmd"))}
    assert on_disk == set(cdr.FRAGMENTS)


def test_numbers_typed_in_the_text():
    t = read("_44-zz-ds7.qmd")
    T = {k[1]: k for k in cdr.turns()}
    g, h, x = lib.growth(), lib.handed(), lib.land()
    for v in (f"${T['w_flood'][3]:.3f}$", f"${T['w_access'][3]:.3f}$", f"${T['w_water'][3]:.3f}$", f"${T['w_seismic'][3]:.3f}$",
              f"{T['pga'][3]:.3f}\\,g", f"c={T['clearance'][3]:.3f}$", f"={g['provision'] - g['modular']:.2f}$", f"${h['truth']:.2f}-{h['z1e4']:.2f}=2.61$",
              f"{h['gust']:.1f}$", f"={x['turn']:.1f}$", f"${lib.disruption_turn():.3f}$", "$615$", "$105$", "$23$",
              f"${100 * min(lib.best_streets()['order_prices']):.1f}$ تا ${100 * max(lib.best_streets()['order_prices']):.1f}$ درصد"):
        assert v in t, v


def test_labels_and_scope():
    t = read("_44-zz-ds7.qmd")
    for k in ("ds7", "why", "inputs", "t1", "t2", "t3", "t4", "t5", "t6", "t7", "t8", "cdr7", "open", "rubric", "manager", "end"):
        assert "{#sec-ch44-zz-" + k + "}" in t
    body = re.sub(r"<!--.*?-->", "", t, flags=re.S)
    assert not re.search(r"\b[AUD]-\d{3}", body)
    for bad in ("نگهبان", "مانع", "حصار", "آشکارساز", "سطح حفاظت", "فاصله امن", "کفایت دارد", "بی‌خطر", "پیشنهاد می‌کنیم", "محکم‌ترین انتخاب"):
        assert bad not in body, bad
    for p in glob.glob(os.path.join(ROOT, "companion", "ch44", "ds7_*.py")):
        with io.open(p, encoding="utf-8") as fh:
            src = fh.read()
        assert "read_rows" not in src and "read_kv" not in src


def test_register():
    assert data.reg("ds7.change_steps")["fractions"] == [0.10, 0.25, 0.50]
    assert data.reg("ds7.layout_price")["q_example"] == 10.0
