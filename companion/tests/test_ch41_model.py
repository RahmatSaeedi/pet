"""Chapter 41 model tests: closed forms by hand, the hand-over schema and the validation rows.

Counts read from the book's own files (review items, traceability, hand-over keys) are
snapshots of 2026-12-03 and are NOT asserted to equal fixed numbers here; only their structure
is."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(41, "model")


def test_rework_by_hand():
    closed, know, fan = [0.05, 0.25, 0.40, 0.30], [0.10, 0.30, 0.60, 0.90], [30, 12, 4, 1]
    parts, tot = m.phase_rework(closed, know, fan)
    assert abs(tot - (0.05 * 0.9 * 30 + 0.25 * 0.7 * 12 + 0.4 * 0.4 * 4 + 0.3 * 0.1)) < 1e-12
    assert abs(tot - 4.12) < 1e-12
    # a phase whose decisions are fully known adds no rework
    assert m.phase_rework([1.0], [1.0], [7])[1] == 0.0


def test_seismic_closed_form_and_limits():
    h0, a0, p = 1e-2, 0.10, 2.5
    am = 2 * m.level_for(1e-4, h0, a0, p)
    # beta -> 0 gives the hazard at the median capacity
    assert abs(m.pf_closed(am, 1e-9, h0, a0, p) - m.hazard(am, h0, a0, p)) < 1e-18
    assert abs(m.pf_closed(am, 0.4, h0, a0, p) / m.hazard(am, h0, a0, p) - math.exp(0.5)) < 1e-12
    assert abs(m.pf_closed(am, 0.4, h0, a0, p) / m.pf_numeric(am, 0.4, h0, a0, p) - 1.0) < 1e-6
    ad = m.level_for(1e-4, h0, a0, p)
    assert abs(m.hazard(ad, h0, a0, p) - 1e-4) < 1e-16
    assert abs(m.level_for(1e-5, h0, a0, p) / ad - 10 ** (1 / p)) < 1e-12
    assert abs(m.capacity_for(1e-5, 0.4, h0, a0, p) / ad - 16.487212707 ** 0.4) < 1e-6


def test_margin_limits():
    n, s = 6, 0.10
    assert abs(m.stack_corr(n, s, 0.0) - m.stack_rss(n, s)) < 1e-12
    assert abs(m.stack_corr(n, s, 1.0) - m.stack_arith(n, s)) < 1e-12
    assert m.stack_rss(n, s) < m.stack_corr(n, s, 0.5) < m.stack_arith(n, s)
    assert abs(m.stack_arith(n, s) / m.stack_rss(n, s) - math.exp(m.Z95 * s * (n - math.sqrt(n)))) < 1e-12


def test_allocation_returns_the_system_value():
    for a in (0.9, 0.95, 0.99):
        w = [4, 2, 3, 2, 1]
        assert abs(math.prod(m.alloc_weighted(a, w)) - a) < 1e-12
        assert abs(m.alloc_equal(a, 5) ** 5 - a) < 1e-12
    assert m.alloc_weighted(0.95, [4, 1])[0] < m.alloc_weighted(0.95, [4, 1])[1]


def test_stale_copies_and_pairs():
    assert abs(m.p_any_stale(1, 0.02) - 0.02) < 1e-15
    assert abs(m.p_any_stale(5, 0.02) - (1 - 0.98 ** 5)) < 1e-15
    assert m.p_any_stale(5, 0.02) < 5 * 0.02          # union bound is an overestimate
    assert [m.pairs(k) for k in (1, 2, 3, 5, 8)] == [0, 1, 3, 10, 28]
    assert m.p_disagree(1, 0.02) == 0.0


def test_scc_on_small_graphs():
    # 0 -> 1 -> 2 -> 0 is one block; 3 hangs off it with no way back
    blocks = sorted(sorted(g) for g in m.scc(4, [(0, 1), (1, 2), (2, 0), (2, 3)]))
    assert blocks == [[0, 1, 2], [3]]
    # no cycle at all: every node alone
    assert sorted(sorted(g) for g in m.scc(3, [(0, 1), (1, 2)])) == [[0], [1], [2]]


def test_review_probabilities_by_hand():
    assert abs(m.p_zero(0.05, 15.0) - math.exp(-0.75)) < 1e-15
    assert m.p_zero(0.0, 15.0) == 1.0
    post = m.posterior_cursory(0.1, 0.05, 0.60, 15.0)
    assert abs(post - 0.1 * math.exp(-0.75) / (0.1 * math.exp(-0.75) + 0.9 * math.exp(-9.0))) < 1e-15
    assert abs(m.posterior_cursory(0.5, 0.3, 0.3, 15.0) - 0.5) < 1e-15   # equal likelihoods leave the prior


def test_capture_recapture_by_hand():
    assert abs(m.lincoln_petersen(60, 50, 30) - 100.0) < 1e-12
    assert abs(m.chapman(60, 50, 30) - (61 * 51 / 31 - 1)) < 1e-12
    assert m.chapman(60, 50, 0) == 61 * 51 - 1                    # finite where Lincoln-Petersen is not
    assert m.lincoln_petersen(60, 50, 0) == float("inf")
    assert abs(m.chapman(40, 40, 40) - 40.0) < 1e-12


def test_register_groups_are_tagged_with_a_ledger_id():
    from homayoun import data
    keys = ("phases", "inputs", "design_basis_demo", "classification", "seismic", "code_map", "vmodel",
            "allocation", "margin_stack", "duplicates", "interfaces", "review_model", "capture",
            "estimate_class", "maturity_project", "trace_definitions", "wall", "drain", "small_loop", "two_readers")
    ids = set()
    for k in keys:
        e = data.entry("ch41." + k)
        assert e["tag"] in ("b", "c"), k
        assert str(e["ledger"]).startswith("A-"), k
        if e["tag"] == "b":
            assert e.get("source"), k          # a tag-b register entry carries its source
        ids.add(int(e["ledger"][2:]))
    assert ids <= set(range(800, 820)) and len(ids) == len(keys)


def test_handover_six_fields_and_tags():
    p = os.path.join(ROOT, "companion", "ch41", "expected", "handover.json")
    h = json.load(open(p, encoding="utf-8"))
    assert len(h) == 19
    for k, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k
    # D-936: every key of this chapter is the book's own arithmetic, so every tag is "m".
    # range_width_pct was "b" until its note was checked: the source prints the two END
    # POINTS (+20, -15) and never the WIDTH, so the 35 is our own subtraction.
    assert all(v["tag"] == "m" for v in h.values())
    assert "+20" in h["estimate.class2.range_width_pct"]["note"]
    assert abs(h["seismic.pf_over_hazard.beta_0p4"]["value"] - math.exp(0.5)) < 1e-9
    assert abs(h["margin.stack.arith_over_rss"]["value"] - m.stack_arith(6, 0.1) / m.stack_rss(6, 0.1)) < 1e-9
    # A widow is a coverage ITEM with no section; an orphan is a LESSON no item cites.
    # The published share counts uncited lessons, so its name is orphan_share (the key
    # was named widow_share and measured orphans, which is the defect this asserts away).
    assert "widow" not in h, "widow_share names the wrong quantity"
    assert 0.0 <= h["trace.lessons.orphan_share"]["value"] <= 1.0


def test_validation_rows_label_their_independence_and_scale():
    p = os.path.join(ROOT, "companion", "ch41", "expected", "checks.json")
    rows = json.load(open(p, encoding="utf-8"))
    labels = {"independent", "rerun", "consistency", "same_exact_numeric", "same_exact_expanded"}
    assert len(rows) >= 9
    for r in rows:
        assert r["ind"] in labels and r["diff"], r["key"]
        if r["se"] is not None:
            assert r["n"], r["key"]            # D-938: a sampling row prints its count with its error
            assert r["se"] > 0, r["key"]
    # a re-run row must be exactly zero or at rounding: it cannot disagree with itself
    for r in rows:
        if r["ind"] == "rerun":
            assert abs(r["rel"]) < 1e-9, r["key"]


def test_the_wall_is_the_one_of_chapter_34_and_its_length_dominates():
    w = load(41, "wall")
    x = w.inputs()
    t = w.with_()
    assert abs(t - 202.9) < 0.1
    assert abs(w.dose(t, x["h0"], x["r0"], x["lam"], x["hours"]) - x["goal"]) < 1e-6
    others = [w.with_(hours=1100.0), w.with_(goal=0.9), w.with_(r0=207.0), w.with_(h0=1.1 * x["h0"])]
    assert all(0 < y - t < 2 for y in others)                   # every one makes the wall thicker
    assert w.with_(lam=15.4) - t > sum(y - t for y in others)


def test_last_sensible_time():
    w = load(41, "wall")
    T = w.last_time(0.4, 240.0, 20.0, 10.0)
    assert abs(T - 8.8) < 1e-12
    assert abs(T * 10.0 + 0.4 * 20.0 - 0.4 * 240.0) < 1e-9      # both ways cost the same there
    assert w.last_time(0.4, 20.0, 20.0, 10.0) == 0.0


def test_four_ways_pay_the_same_costs():
    w = load(41, "wall")
    f = {k: sum(v) for k, v in w.four_ways().items()}
    assert abs(f["203 now"] - 115.8) < 1e-9 and abs(f["230 now"] - 81.0) < 1e-9
    assert abs(f["216 now"] - 67.2) < 1e-9 and abs(f["wait"] - 67.8) < 1e-9
    g = w.four_ways(0.0)                                         # free concrete: only rework and waiting are left
    assert g["230 now"] == (0.0, 0.0, 0.0) and abs(sum(g["wait"]) - 48.0) < 1e-9
    c1 = w.even_price(False)
    h = w.four_ways(c1)
    assert abs(c1 - 24 / 7.8) < 1e-9 and abs(sum(h["wait"]) - sum(h["216 now"])) < 1e-9
    assert abs(w.even_price(True) - 28 / 10.6) < 1e-9
    assert abs(f["wait"] - w.thinner_saving() - 63.4) < 1e-9


def test_the_smallest_cut_of_the_small_table():
    s = load(41, "l_small")
    assert s.min_cut(3, [(0, 1), (1, 2), (2, 0)])[0] == 1
    assert s.min_cut(3, [(0, 1), (1, 2)])[0] == 0
