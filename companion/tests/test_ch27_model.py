"""Chapter 27 model: hand-checked tests (pure functions only)."""
import math

import pytest

from homayoun.chapters import load

m = load(27, "model")


def test_decay_factor_six_days():
    # 2^(-144/65.924) by hand = exp(-2.18434*0.693147) = 0.2200
    assert m.decay_factor(144.0, 65.924) == pytest.approx(0.22001, abs=2e-5)
    assert m.to_six_day(1.0, 65.924) == pytest.approx(0.22001, abs=2e-5)
    assert m.from_six_day(1.0, 65.924) == pytest.approx(4.5452, abs=2e-4)


def test_nea_round_numbers():
    # NEA: ~1 %/h, 22.3 % per day, +28.7 % with T = 66 h
    assert m.loss_per_hour(66.0) == pytest.approx(0.01045, abs=1e-4)
    assert 1 - m.decay_factor(24.0, 66.0) == pytest.approx(0.2228, abs=1e-3)
    assert m.extra_day_increase(66.0) == pytest.approx(0.2867, abs=1e-3)


def test_saturation_and_activity():
    lam = math.log(2) / (65.924 * 3600)
    assert m.saturation_fraction(lam, 5 * 86400.0) == pytest.approx(0.7168, abs=1e-4)
    # A = F Y (1 - e^{-lT}) ; per fission/s with Y = 0.06
    a = m.activity_growth(1.0e15, 0.06, lam, 5 * 86400.0)
    assert a == pytest.approx(1.0e15 * 0.06 * 0.7168, rel=1e-3)
    f = m.fission_rate_for_activity(a, 0.06, lam, 5 * 86400.0)
    assert f == pytest.approx(1.0e15, rel=1e-9)


def test_cumulative_yield_is_sum():
    s = sum(m.yield_ind(n) for n in ("Mo-99", "Nb-99", "Nb-99m")) + m.yield_cum("Zr-99")
    assert s == pytest.approx(m.yield_cum("Mo-99"), rel=2e-6)


def test_growth_backout():
    s0 = m.back_out_start_share(0.786, 8.0, 0.005, 0.05)
    assert m.demand_growth_factor(s0, 8.0, 0.005, 0.05) == pytest.approx(10000 / 9000, abs=2e-3)


def test_capacity_arithmetic():
    t = m.reactor_table()
    assert m.weekly_sum(t) == pytest.approx(30590)
    assert m.yearly_sum(t) == pytest.approx(1148500)
    assert m.n_minus_one(t, 10000.0)["rest"] == pytest.approx(21990)
    assert m.required_capacity(10000.0, 0.35) == pytest.approx(13500)


def test_enrichment_accounting():
    # 93 % by weight: N238/N235 = (7/93)(235.04/238.05)
    r = m.atom_ratio_238_235(93.0, 235.0439, 238.0508)
    assert r == pytest.approx(7 / 93 * 235.0439 / 238.0508, rel=1e-6)
    assert m.u_mass_per_u235(19.75) == pytest.approx(1 / 0.1975)


def test_chain_saturates_at_cumulative_yield():
    # at saturation the last member holds N = F Y_cum / lam; Mo-99 lam = ln2/65.924 h
    f_rate, lam = 1.0e15, math.log(2) / (65.924 * 3600.0)
    n = m.chain_atoms("mo99", f_rate, 3.0e8)[-1]
    assert n == pytest.approx(f_rate * m.chain_final_yield("mo99") / lam, rel=1e-6)


def test_arrival_fraction_limits():
    # long irradiation: every atom has arrived (fraction -> 1); I-131 lags (Te-131m)
    assert m.arrival_fraction("mo99", 5 * 86400.0) == pytest.approx(0.99988, abs=2e-5)
    assert m.arrival_fraction("i131", 5 * 86400.0) < m.arrival_fraction("mo99", 5 * 86400.0)
    assert m.arrival_fraction("i131", 1e9) == pytest.approx(1.0, abs=1e-6)


def test_ng_rate_and_specific_activity_by_hand():
    # sigma0 = 1 b, I0 = 0, phi = 1e14: R = 1e-24 * 1e14 = 1e-10 /s
    assert m.ng_rate_per_atom(1.0, 0.0, 1.0e14, 40.0) == pytest.approx(1.0e-10)
    # epithermal part: I0 phi / f = 4 b * 1e14 / 40 -> adds 1e-11
    assert m.ng_rate_per_atom(1.0, 4.0, 1.0e14, 40.0) == pytest.approx(1.1e-10)
    # short time, no depletion: A/m = R N lam t
    lam = 1e-6
    assert m.specific_activity_ng(1e-10, 1e22, lam, 10.0) == pytest.approx(
        1e-10 * 1e22 * (1 - math.exp(-1e-5)))
    # carrier free: lam N_A / M
    assert m.carrier_free_sa(100.0, 1e-6) == pytest.approx(
        1e-6 * 6.02214076e23 / 100.0, rel=1e-6)


def test_inventory_balance_closes_to_zero():
    # 20 + 2 - 1 - 0.489 = 20.511 -> difference 0
    assert m.inventory_balance(20.0, 2.0, 1.0, 0.489, 20.511) == pytest.approx(0.0, abs=1e-12)
    # leaving the fission term out shows the 489 g gap
    assert m.inventory_balance(20.0, 2.0, 1.0, 0.0, 20.511) == pytest.approx(0.489)


def test_indicator_sum_over_all_1024_states():
    from itertools import product
    q = 0.15
    tot = 0.0
    for state in product((0, 1), repeat=10):
        p = 1.0
        for s in state:
            p *= q if s else 1 - q
        tot += p
    assert tot == pytest.approx(1.0, abs=1e-12)
    # 3-unit toy: capacities 5, 3, 1, q = 0.2, P(available < 5) = P(unit 5 out) = 0.2
    cap, q = (5, 3, 1), 0.2
    pr = 0.0
    for state in product((0, 1), repeat=3):
        p = 1.0
        for s in state:
            p *= q if s else 1 - q
        if sum(x for x, s in zip(cap, state) if not s) < 5:
            pr += p
    assert pr == pytest.approx(0.2)


# ---- hand-over contract (D-929, D-936): six fields, authored tags -------------------------
import json
import os

_HO = os.path.join(os.path.dirname(__file__), "..", "ch27", "expected", "handover.json")
_FIELDS = {"value", "unit", "note", "tag", "source", "retrieved"}
# Retrieved convention (one per chapter): a/b keys carry the retrieval date of their register
# entry, every tag-m key carries the computation date of the hand-over.
_DATES = {"a": {"2026-11-19"}, "b": {"2026-12-02"}, "m": {"2026-12-23"}}


def _handover():
    with open(_HO, encoding="utf-8") as fh:
        return json.load(fh)


def test_handover_carries_six_fields_everywhere():
    h = _handover()
    assert len(h) == 40
    for k, v in h.items():
        assert set(v) == _FIELDS, k
        for f in ("note", "source", "retrieved", "unit"):
            assert isinstance(v[f], str) and v[f].strip(), (k, f)
        assert v["tag"] in ("a", "b", "c", "m"), k
        assert isinstance(v["value"], float), k
        if v["tag"] in _DATES:
            assert v["retrieved"] in _DATES[v["tag"]], k


def test_handover_tags_are_authored_per_key():
    h = _handover()
    # only the NEA demand figure is read as printed; nothing here is a bare assumption
    assert sorted(k for k, v in h.items() if v["tag"] == "b") == ["demand.weekly.end_2022"]
    a = sorted(k for k, v in h.items() if v["tag"] == "a")
    assert a == sorted([k for k in h if k.startswith("yield.")] + ["sixday.half_life_used"])
    # a value computed from a (c) input is never (b) or (a): the note says the assumption
    for k in ("world.fission_power_lower_bound", "world.u235_fissioned_per_week",
              "ng.rate_per_atom.trap", "ng.specific_activity.5d_natural"):
        assert h[k]["tag"] == "m", k
        assert "tag c" in h[k]["note"], k
    # computed values from benchmark inputs are not themselves benchmark
    for k in ("fission.rate_per_MW", "demand.weekly.with_orc", "capacity.weekly_nameplate_sum"):
        assert h[k]["tag"] == "m", k


def test_handover_notes_are_generated_from_their_basis():
    h = _handover()
    n12 = h["sixday.factor.eob_to_6day.delay_12h"]["note"]
    assert "12 h from EOB to EOP" in n12
    # the delay basis of the mass per six-day curie is named, both bases, from the variables
    sa = h["ng.specific_activity.5d_natural"]
    note = sa["note"]
    assert "2.299 g if the delay from EOB to EOP is 0 h" in note
    assert "2.608 g if it is 12 h" in note
    assert 4.5452 / sa["value"] == pytest.approx(2.299, abs=1e-3)
    # the NEA quotes in the notes are the register values, not typed
    assert "NEA quotes 22.3 %" in h["sixday.loss_per_day"]["note"]
    assert "NEA quotes 28.7 %" in h["sixday.extra_day_increase"]["note"]


# ---- lessons added in the readability rewrite -----------------------------------------------
def test_puzzle_by_hand():
    r = load(27, "puzzle").solve()
    # 1000 Ci at EOP: 1000 x 0.22001 = 220.0 six-day Ci
    assert r["paid"] == pytest.approx(220.0, abs=0.1)
    # 220.0 six-day Ci x 1.8822e18 fissions each
    assert r["fis"] == pytest.approx(220.0 * 1.8822e18, rel=1e-3)


def test_price_ladder_by_hand():
    r = load(27, "l_ladder").solve(5.0, 12.0)
    lam = math.log(2) / (65.924 * 3600)
    atoms = 3.7e10 / lam
    kappa = 0.71683 / 1.26172
    assert r["atoms"] == pytest.approx(atoms, rel=1e-6)
    assert r["six"] == pytest.approx(
        atoms / 0.0610873 / kappa * 2 ** (156 / 65.924), rel=1e-4)


def test_shortage_probability_by_hand():
    lc = load(27, "l_common")
    # lesson: 5, 4, 3 need 6, q = 0.2 -> three pairs and all three: 3(.04)(.8) + .008
    assert lc.p_below([5, 4, 3], [0.2] * 3, 6) == pytest.approx(0.104)
    # example 27.10: 8, 6, 3, 3 need 10, q = 0.1 -> three pairs, four triples, all four
    assert lc.p_below([8, 6, 3, 3], [0.1] * 4, 10) == pytest.approx(
        3 * 0.0081 + 4 * 0.0009 + 0.0001)


def test_shared_cause_limits():
    lc = load(27, "l_common")
    # no shared event: the independent answer; more shared events: more shortage
    p0 = lc.shared(0.0, 0.15, 10000.0)
    assert p0 == pytest.approx(0.00269, abs=1e-5)
    assert lc.shared(0.01, 0.15, 10000.0) == pytest.approx(0.00654, abs=1e-5)
    # Europe out, by hand: any of three large units, or two of the three small ones
    big = 1 - 0.85 ** 3
    two = 3 * 0.15 ** 2 * 0.85 + 0.15 ** 3
    cap = [3000, 3200, 3000, 500, 540, 350]
    assert lc.p_below(cap, [0.15] * 6, 10000) == pytest.approx(big + (1 - big) * two)


def test_iaea_2010_statement_is_consistent():
    # 12 000 six-day Ci/week at 0.735 mg each, 52 weeks, + 0.1694 capture per fission,
    # against 40-50 kg of 93 % HEU: 1.2-1.4 %, inside "less than 5 %"
    used = 12000 * 0.7346e-3 * 52 * 1.1694 / 1000.0
    assert used / (50 * 0.93) == pytest.approx(0.0115, abs=2e-4)
    assert used / (40 * 0.93) == pytest.approx(0.0144, abs=2e-4)


def test_waste_uses_the_slow_precursors():
    """I-131, Xe-133 and Pm-147 are below their cumulative yields after 5 d."""
    w = load(27, "l_waste")
    assert m.arrival_fraction("i131", 5 * 86400.0) == pytest.approx(0.947, abs=1e-3)
    # two-member chain I-133 (20.83 h) -> Xe-133 (5.2475 d), direct yields left out
    import math
    l1, l2, t = math.log(2) / 20.83, math.log(2) / (5.2475 * 24), 120.0
    two = 1 - (l1 * (1 - math.exp(-l2 * t)) - l2 * (1 - math.exp(-l1 * t))) / (l1 - l2)
    plain = 1 - math.exp(-l2 * t)
    assert (1 - two) / plain == pytest.approx(0.796, abs=2e-3)
    assert 0.77 < m.arrival_fraction("xe133", t * 3600.0) < 0.796   # Xe-133m lowers it further
    # Pm-147 rises after the irradiation, because Nd-147 is still decaying
    assert w.activity("Pm-147", 5.0, 30.0) > 5 * w.activity("Pm-147", 5.0)
    # caesium and strontium overtake cerium and promethium between year 4 and 5
    def pair(y, a, b):
        return w.activity(a, 5.0, y * 365.25) + w.activity(b, 5.0, y * 365.25)
    assert pair(4.0, "Ce-144", "Pm-147") > pair(4.0, "Cs-137", "Sr-90")
    assert pair(5.0, "Ce-144", "Pm-147") < pair(5.0, "Cs-137", "Sr-90")


def test_true_floor_of_the_fissions_required():
    """T -> 0 and d -> 0: atoms per curie / yield, divided by the six-day factor only."""
    lam = 2.9206e-6
    floor = 3.7e10 / lam / 0.0610873 / 0.22001
    assert floor == pytest.approx(9.43e17, rel=1e-3)
    solve = load(27, "l_ladder").solve
    assert solve()["six"] / floor == pytest.approx(2.0, abs=0.01)


def test_shared_cause_in_the_small_market_by_hand():
    lc = load(27, "l_common")
    q = (0.2 - 0.05) / 0.95
    no = q * q * 0.8 + 2 * q * (1 - q) * 0.2 + q * q * 0.2
    t = lc.toy()
    assert t["p"] == pytest.approx(0.05 + 0.95 * no)
    assert t["p"] == pytest.approx(0.1242, abs=1e-4)
    assert 0.05 + 0.95 * t["qi"] == pytest.approx(0.2)       # total outage unchanged


def test_without_the_stopped_unit():
    """The nine units without MURR: 27 590, the rest without three largest 9590."""
    lc = load(27, "l_common")
    _, cap, _ = lc.table(skip="MURR")
    assert sum(cap) == 27590 and len(cap) == 9
    assert sum(sorted(cap)[:-3]) == 9590
    assert lc.p_below(cap, [0.15] * 9, 10000) == pytest.approx(0.00937, abs=1e-5)
    assert lc.shared(0.01, 0.15, 10000.0, skip="MURR") == pytest.approx(0.01812, abs=1e-5)


def test_product_rule_with_different_q():
    lc = load(27, "l_common")
    # 5 (q 0.1), 4 and 3 (q 0.2), need 6: any two out is short
    a, b, d = 0.1, 0.2, 0.2
    hand = a * b * (1 - d) + a * (1 - b) * d + (1 - a) * b * d + a * b * d
    assert lc.p_below([5, 4, 3], [a, b, d], 6) == pytest.approx(hand)
