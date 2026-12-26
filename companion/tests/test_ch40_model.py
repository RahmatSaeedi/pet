"""Chapter 40 model tests: closed forms by hand and the hand-over schema.

Counts read from the book's own files (ledger sizes, register rows, chapter
status) are snapshots and are NOT asserted to equal fixed numbers; only their
structure and internal consistency are."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(40, "model")


def test_chain_product_and_bonferroni_by_hand():
    ps = [0.9] * 3
    assert abs(m.chain_product(ps) - 0.729) < 1e-12
    assert abs(m.chain_bonferroni(ps) - 0.7) < 1e-12
    # the union bound never exceeds the product for independent links
    assert m.chain_bonferroni(ps) <= m.chain_product(ps)
    assert m.chain_weakest([0.9, 0.5, 0.99]) == 0.5


def test_redundant_support_limits():
    assert abs(m.redundant_support([0.8, 0.8]) - 0.96) < 1e-12
    assert abs(m.redundant_support([0.8]) - 0.8) < 1e-12


def test_rigor_optimum_is_a_minimum_with_residual_c_over_k():
    h, k, c = 50.0, 0.4, 2.0
    d = m.rigor_optimum(h, k, c)
    assert m.rigor_cost(d, h, k, c) < m.rigor_cost(d * 1.05, h, k, c)
    assert m.rigor_cost(d, h, k, c) < m.rigor_cost(d * 0.95, h, k, c)
    assert abs(h * math.exp(-k * d) - c / k) < 1e-12
    assert m.rigor_optimum(1.0, 0.5, 1.0) == 0.0


def test_beta_factor_limits():
    q, n = 0.01, 3
    assert abs(m.levels_fail_beta(q, n, 0.0) - q ** n) < 1e-15
    assert abs(m.levels_fail_beta(q, n, 1.0) - q) < 1e-15
    assert m.levels_fail_beta(q, n, 0.1) > 100 * m.levels_fail_independent(q, n)


def test_psr_square_root_law_and_flat_optimum():
    r, a, lam = 240.0, 1.0, 6.0
    ts = m.psr_optimum(r, a, lam)
    assert abs(ts - math.sqrt(80.0)) < 1e-12
    for k in (0.5, 2.0, 3.0):
        ratio = m.psr_cost_rate(k * ts, r, a, lam) / m.psr_cost_rate(ts, r, a, lam)
        assert abs(ratio - (k + 1.0 / k) / 2.0) < 1e-12
    assert abs(m.psr_optimum(4 * r, a, lam) / ts - 2.0) < 1e-12


def test_review_geometric_series():
    assert abs(m.review_total(400, 0.35) - 400 / 0.65) < 1e-9
    assert abs(m.review_total(400, 0.35, 1) - 400.0) < 1e-12
    assert m.review_rounds_to_residual(400, 0.35, 5) == 6


def test_sampling_detection_by_hand():
    assert m.sample_for_detection(0.05, 0.95) == 59
    assert m.detect_probability(0.05, 59) >= 0.95
    assert m.detect_probability(0.05, 58) < 0.95
    assert m.sample_with_one_bad(0.05, 0.95) == 93
    assert m.sample_finite(300, 15, 0.95) == 54 and m.sample_finite(600, 30, 0.95) == 56


def test_rss_never_exceeds_linear():
    parts = [0.06, 0.02, 0.01, 0.015]
    assert m.allowance_rss(parts) < m.allowance_linear(parts)
    assert abs(m.allowance_rss([0.03, 0.04]) - 0.05) < 1e-12
    # a delay has a sign: added as it is, never in squares
    assert abs(m.allowance([0.03, 0.04], [0.01]) - 0.06) < 1e-12
    assert m.allowance([0.03, 0.04], [0.01]) > m.allowance_rss([0.03, 0.04, 0.01])


def test_leaves_multiply_to_the_dose_and_store_room_bound():
    w = load(40, "wall")
    v = w.leaves()
    assert abs(v["decay"] - 0.832) < 1e-3
    assert abs(v["behind"] - 0.1 * w.wall()["f"][14]) < 2e-4      # same dose as Chapter 34
    s = w.store()
    assert s["bound"] < 0.1 < s["third"] and 34 < s["d_goal"] < 36


def test_expected_cost_catch_early_helps():
    mult = [1, 5, 25, 100, 500]
    base = m.expected_cost(mult, [0.5] * 5)
    assert abs(base - 58.0) < 1e-9
    assert m.expected_cost(mult, [0.8] + [0.5] * 4) < base < m.expected_cost(mult, [0.0] + [0.5] * 4)


def test_register_group_is_tagged_c_with_ledger():
    from homayoun import data
    for key in ("instrument_ladder", "decision_rights", "stage_maturity", "chain_links", "graded",
                "defence", "sar_outline", "margin", "review", "inspection", "nonconformance",
                "modification", "psr", "closure_route", "fictional_regulator", "claim_chain"):
        e = data.entry("ch40." + key)
        assert e["tag"] == "c" and str(e["ledger"]).startswith("A-"), key
    ids = {int(data.entry("ch40." + k)["ledger"][2:]) for k in ("instrument_ladder", "psr", "claim_chain")}
    assert ids <= set(range(780, 800))


def test_sar_outline_feeders_exist_in_the_outline():
    import yaml
    from homayoun import data
    d = yaml.safe_load(open(os.path.join(ROOT, "outline", "chapters.yml"), encoding="utf-8"))
    nums = {ch["n"] for p in d["parts"] for ch in p["chapters"]}
    for s in data.reg("ch40.sar_outline")["chapters"]:
        assert set(s["feeders"]) <= nums, s["id"]
        assert s["kind"] in ("doc", "calc", "test", "demo")


def test_handover_six_fields_and_tags():
    p = os.path.join(ROOT, "companion", "ch40", "expected", "handover.json")
    h = json.load(open(p, encoding="utf-8"))
    assert len(h) >= 12
    for k, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k
        assert v["tag"] == "m", k          # every key of this chapter is computed here
    # structure of the snapshot counts, not their values
    assert 0.0 <= h["ledger.register.tag_c_share"]["value"] <= 1.0
    assert h["standards.register.reopen_before_print"]["value"] <= h["standards.register.rows"]["value"]
    assert abs(h["evidence.chain.erosion.reference_case.bonferroni"]["value"] - 0.4) < 1e-9


def test_validation_rows_name_the_second_route_and_agree():
    p = os.path.join(ROOT, "companion", "ch40", "expected", "checks.json")
    rows = json.load(open(p, encoding="utf-8"))
    assert len(rows) >= 8
    for r in rows:
        assert r["indep"] in {"sampling", "stepping", "grid", "sum"}, r["name"]
        assert abs(r["rel"]) < 0.01, r["name"]


def test_finite_lot_and_correlated_margin_by_hand():
    assert m.sample_finite(100, 5, 0.95) == 45
    assert m.detect_finite(100, 5, 44) < 0.95 <= m.detect_finite(100, 5, 45)
    assert abs(m.allowance_correlated([0.03, 0.04], 1.0) - 0.07) < 1e-12
    assert abs(m.allowance_correlated([0.03, 0.04], 0.0) - 0.05) < 1e-12


def test_wall_story_of_the_lessons():
    w = load(40, "wall").wall()
    assert w["now"] < 1 < w["with_third"] and w["after"] < 1 < w["after"] * w["measured"]
    assert w["now"] * 1.04 ** 2 < 1 < w["now"] * 1.04 ** 3
