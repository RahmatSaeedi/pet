"""Design studio X: the numbers typed in chapters/61/_61-zz-ds10.qmd against the programs, the rules of the model against a second
implementation (brute force over all choices of patients, step-by-step decay), and the values handover.py publishes."""
import itertools
import json
import math
import os
import sys

import pytest

from homayoun.report import ROOT

HERE = os.path.join(ROOT, "companion", "ch61")
_SAVE = list(sys.path), {n: sys.modules.pop(n, None) for n in ("common", "ds10", "puzzle")}
sys.path.insert(0, HERE)
import common as c  # noqa: E402
import ds10 as old  # noqa: E402
import ds10_day as d  # noqa: E402
import ds10_turn as t  # noqa: E402
import puzzle  # noqa: E402

sys.path[:] = _SAVE[0]
for _n, _m in _SAVE[1].items():
    sys.modules.pop(_n, None)
    if _m is not None:
        sys.modules[_n] = _m

TEXT = open(os.path.join(ROOT, "chapters", "61", "_61-zz-ds10.qmd"), encoding="utf-8").read()


def typed(value, spec, near=""):
    """The rounded value stands in the text, inside the sentence or row that contains `near`."""
    x = format(value, spec)
    assert any(near in ln and x in ln for ln in TEXT.splitlines()), (x, near)


def test_sheet_1():
    for v in d.VIALS:
        typed(v, ".2f", "به‌ترتیب")
    typed(d.NEED, ".2f", "جمعشان")
    typed(d.KEEP, ".3f", "بخش بر")
    typed(d.EOB, ".1f", "بخش بر")
    typed(d.T / math.log(2), ".1f", "t_\\mathrm b=-")
    typed(d.BEAM, ".0f", "t_\\mathrm b=-")
    assert 1.5 < 100 * (d.EOB / 45.5 - 1) < 2.5
    assert d.activity(90) == pytest.approx(d.NEED)
    assert 0.45 < d.activity(d.FILLED) / d.EOB < 0.55


def test_second_route_by_brute_force():
    """All sets of patients are tried; decay is walked minute by minute.  Different code, same physical rule."""
    step = 0.5 ** (1 / d.T)
    need = [[1 / math.prod([step] * int(m)) for m in v] for v in d.offsets(d.BASE)]
    for D in (10, 30, 60):
        f = math.prod([step] * D)
        for w, n in ((v, len(v)) for v in need):
            best = max(k for k in range(n + 1) for s in itertools.combinations(w, k) if sum(s) <= f * sum(w) * (1 + 1e-9))
            assert best == d.served(w, f * sum(w))
        pool = [x for v in need for x in v]
        lost = d.lost_anew(d.BASE, d.factor(D))
        keep = lambda k: sum(pool) - max(sum(s) for s in itertools.combinations(pool, k))      # noqa: E731
        assert keep(lost) <= f * sum(pool) * (1 + 1e-9) and keep(lost - 1) > f * sum(pool)
    q = dict(puzzle.BASE, road=d.HOSP[1][0])
    for D in (10, 30, 60):
        assert 6 - puzzle.served_one(puzzle.need(q), 0.0, D, q)[0] == d.lost_by_vial(d.BASE, d.factor(D))[1]


def test_beam_stop_step_by_step():
    lam, dt = math.log(2) / d.T, 0.002
    a, n = 0.0, round(d.BEAM / dt)
    for i in range(n):
        if i == n // 2:
            a *= math.exp(-lam * 10)
        a += (d.SAT - a) * lam * dt
    assert a / d.EOB == pytest.approx(d.beam_factor(10, d.BEAM), abs=2e-3)


def test_sheet_2():
    x = d.day(d.BASE, d.BEAM)
    assert [x[p][1] for p in d.PLACES] == [0, 1, 1, 3, 1, 1]
    assert [d.day(dict(d.BASE, D=60), d.BEAM)[p][1] for p in d.PLACES] == [0, 2, 4, 5, 2, 1]
    f, share = d.factor(10), [[d.RESIDUE * d.DOSE * z for z in w] for w in d.shares(d.BASE)]
    typed(100 * (1 - f), ".1f", "در سطرهای ۳ و ۴، هر دو")
    typed(d.NEED * (1 - f), ".2f", "**سطر ۳:")
    typed(share[0][-1], ".2f", "**سطر ۳:")
    assert share[0][-1] == pytest.approx(share[2][-1])                            # the two last patients 280 min after leaving
    top = sorted((z for w in share for z in w), reverse=True)
    assert d.NEED * (1 - f) < top[0]
    rest = 0
    for v, w in zip(d.VIALS, share):
        assert v * (1 - f) < w[-1]
        rest += w[-1] - v * (1 - f)
    assert rest > top[0] + top[1]
    typed(d.NEED * (1 - d.beam_factor(10, d.BEAM)), ".2f", "**سطرهای ۲، ۵ و ۶")
    typed(sum(share[1][3:]) * (1 - f), ".2f", "**سطرهای ۲، ۵ و ۶")
    typed(d.NEED * (1 - d.factor(30)), ".2f", "**تأخیرهای طولانی‌تر")
    typed(top[0] + top[1], ".2f", "**تأخیرهای طولانی‌تر")
    assert d.NEED * (1 - d.factor(30)) < top[0] + top[1]
    assert all(v * (1 - d.factor(30)) < w[-1] for v, w in zip(d.VIALS, share))
    typed(t.topup(), ".1f", "**خاموش شدن باریکه")


def test_sheet_3():
    s = t.steps()
    assert all(a <= b for _, a, b in s)
    assert s[3][1:] == (3, 3) and round(s[3][0]) == 31 and round(s[4][0]) == 40
    two = 2 * d.RESIDUE * d.DOSE * d.shares(d.BASE)[0][-1]
    assert d.T * math.log2(d.NEED / (d.NEED - two)) == pytest.approx(s[3][0], abs=0.1)
    typed(min(t.ties().values()), ".0f", "کمترین عدد جدول")
    v = t.together()[0.5]
    assert v[1] > 25 and v[3] > 0.95 and "در بیشتر از $95$ درصد هزار نمونه کوتاه‌ترین تأخیری که سطرهای ۳ و ۴ را برابر می‌کند از $25$" in TEXT
    assert [round(100 * t.invented_days(*b)) for b in ((1, 15), (15, 30), (30, 60))] == [100, 92, 85]
    r = {k: [v[p] for p in d.PLACES] for k, v in t.rules().items()}
    x = d.day(d.BASE, d.BEAM)
    assert r["base"] == [x[p][1] for p in d.PLACES]                               # two routes, one result
    for D in (10, 30, 60):
        y = d.day(dict(d.BASE, D=D), d.BEAM)
        assert [t.run(p, D=float(D)) for p in d.PLACES] == [y[p][1] for p in d.PLACES]
    assert r["fixed"] == [3, 3, 3, 3, 1, 1] and r["close"] == [2, 2, 2, 3, 1, 1] and r["same_split"] == [0, 3, 3, 3, 1, 1]
    assert r["first"] == [0, 0, 1, 3, 1, 1] and r["more_beam"] == [0, 0, 1, 3, 1, 1]
    assert r["one_vial"] == [0, 1, 1, 1, 1, 1] and set(r["margin"]) == {0} and r["fill_last"][3] == 1
    assert r["margin_fixed"] == [3, 3, 3, 3, 1, 1] and r["margin_close"] == [2, 2, 2, 2, 0, 0] and set(r["early_fixed"]) == {0}
    assert d.clock(t.LAST) == "16{:}10" and t.run("before", D=60.0, close=t.LAST) == 6 and "شش نفرشان" in TEXT
    assert t.run("tests", D=60.0) == 5 and "پنج نوبت از دست می‌رود، حتی" in TEXT
    assert t.run("tests", D=1.0) == 3 and "یک دقیقه تأخیر پس از پر شدن هم سه نوبت" in TEXT


def test_sheet_4():
    p = t.price()
    typed(100 * (p["k"] - 1), ".1f", "ده دقیقه حاشیه یعنی")
    typed(p["beam1"] - p["beam0"], ".1f", "فقط $1")
    typed(p["per_min"], ".2f", "برای بمباران ما")
    assert t.per_minute(d.T) == pytest.approx(1)
    typed(p["lead_mm"], ".2f", "دست‌کم $3.90")
    typed(p["wall_cm"], ".1f", "دیوار اتاق سیکلوترون در این حساب")
    typed(p["cell_ratio"], ".1f", "یک عدد بزرگ‌تر")
    typed(p["cell_mm"], ".1f", "یک عدد بزرگ‌تر")
    for h in range(3):
        g = t.shorter_gap(h)
        typed(g, ".1f", "| فاصله کوتاه‌تر")
        road, n = d.HOSP[h]
        need = sum(2 ** ((road + d.PREP + 10 + g * i) / d.T) for i in range(n))
        assert need == pytest.approx(sum(d.shares(d.BASE)[h]), rel=1e-6)
    r = old.ROWS
    typed(old.RATIO, ".1f", "نسبت $381.7/36.9$")
    typed(r[0][5] / r[-1][5], ".0f", "در دقیقه باریکه حدود")
    assert old.NO_WAIT == pytest.approx(1) and round(20 * old.LAB / 60) == 22 and old.FIRST == 140 and 19 * 30 / 60 == 9.5
    assert 2 < old.LAB / 30 <= 3                                                  # one batch every half hour: three lines at once


def test_day_of_your_own():
    four = dict(d.BASE, hosp=[*d.HOSP, (20.0, 6)])
    one = dict(d.BASE, hosp=[(r, n) for r, (_, n) in zip((40.0, 100.0, 180.0), d.HOSP)])
    f = d.factor(10)
    for q, tests, road in ((four, 4, None), (one, 3, 3)):
        v = d.shares(q)
        need = d.RESIDUE * d.DOSE * sum(sum(w) for w in v)
        beam = d.beam_min(need / d.KEEP)
        assert d.lost_anew(q, f) == 1 and d.lost_anew(q, d.beam_factor(10, beam)) == 1 and sum(d.lost_by_vial(q, f)) == tests
        assert len(v[1][3:]) - d.served(v[1][3:], f * sum(v[1][3:])) == 1          # row 6, hospital B
        if road:
            assert sum(d.lost_by_vial(q, f)) == road
    assert t.own_days()["one_road"] == [3, 2, 1]


def test_published_values_did_not_move():
    ho = json.load(open(os.path.join(HERE, "expected", "handover.json"), encoding="utf-8"))
    assert ho["ds10.eob_per_day_one_batch_over_twenty_batches"]["value"] == pytest.approx(old.RATIO)
    assert ho["ds10.eob_per_day_five_batches_GBq"]["value"] == pytest.approx(old.ROWS[3][4])
    keys = json.load(open(os.path.join(HERE, "expected", "ds10_keys.json"), encoding="utf-8"))
    for k, v in keys.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"} and v["tag"] == "m" and v["note"], k
    assert [keys[f"ds10.lost_{p}"]["value"] for p in d.PLACES] == [0, 1, 1, 3, 1, 1]
    assert keys["ds10.exact_batch_GBq"]["value"] == pytest.approx(d.EOB)
    assert all(ho[k]["value"] == v["value"] for k, v in keys.items())


def test_kerma_table():
    """By hand, activity at the start of the stage: 10 uGy/h for 31.4 GBq; 16.44 uGy/h for 6 GBq; driver 6.95 uGy for 6 GBq over 90 min."""
    p, eff = d.person(), d.T / math.log(2) * (1 - d.factor(90))
    assert p["cell"] == pytest.approx(10 * d.EOB / 31.4 / 60, rel=0.01)
    assert p["pack"] == pytest.approx(16.44 / 6 * d.activity(75) / 60, rel=0.01)
    assert p["driver"] * eff * 6 / d.VIALS[1] == pytest.approx(c.values("lessons")["drv_scatter"] * 6 / (c.PK["A_dispatch_MBq"] / 1000), rel=1e-6)
