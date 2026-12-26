"""Chapter 65 model tests: each formula against a hand calculation, and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(65, "model")


def test_cpm_chain_with_release_date():
    # A(3) -> B(4); a release date of 5 on B (dummy activity of length 5 feeding B) delays B to 5
    tasks = [("A", 3, []), ("rel", 5, []), ("B", 4, ["A", "rel"])]
    res, length, _ = m.cpm(tasks)
    assert length == 9 and res["B"]["ES"] == 5


def test_run_of_clean_batches_hand():
    # n=1, p=0.5: (1-0.5)/(0.5*0.5) = 2 (geometric); p=0.5, n=2: (1-0.25)/(0.5*0.25) = 6
    assert abs(m.expected_batches_to_run(0.5, 1) - 2.0) < 1e-12
    assert abs(m.expected_batches_to_run(0.5, 2) - 6.0) < 1e-12
    assert abs(m.expected_batches_markov(0.5, 2) - 6.0) < 1e-9
    assert abs(m.p_pass_run(0.1, 3) - 0.729) < 1e-12


def test_retest_moments_hand():
    # q = 0.5, d = 10, rho = 0.5: E[D] = 10 + 1 * 15 = 25; Var = (15)^2 * 0.5 / 0.25 = 450
    assert abs(m.expected_duration(10, 0.5, 0.5) - 25.0) < 1e-12
    assert abs(m.var_duration(10, 0.5, 0.5) - 450.0) < 1e-9
    assert abs(m.expected_attempts(0.5) - 2.0) < 1e-12


def test_valid_probability():
    # exp(-0.05 * 2) = 0.904837...
    assert abs(m.p_valid(0.05, 2.0) - math.exp(-0.1)) < 1e-15


def test_p_verified_independent_items():
    e = {"a": 0.1, "b": 0.2}
    assert abs(m.p_verified(["a", "b"], e) - (1 - 0.1 * 0.2)) < 1e-15
    assert abs(m.p_verified_shared(["a", "b"], e, 0.05) - 0.95 * (1 - 0.02)) < 1e-15


def test_union_bound_and_any_bite():
    assert abs(m.p_any_bite([0.5, 0.5]) - 0.75) < 1e-15


def test_decision_rule():
    assert m.wait_worth_it(0.80, 0.84, 0.01, 3) is True
    assert m.wait_worth_it(0.80, 0.84, 0.02, 3) is False


def test_flow_peak_hand():
    # t* = tau ln(lambda0/c); with lambda0 = c e, tau = 4: t* = 4
    lam, tau = math.e * 10.0, 4.0
    assert abs(m.peak_time(lam, tau, 10.0) - 4.0) < 1e-12


def test_list_schedule_bound():
    tasks = [("a", 4, []), ("b", 4, []), ("c", 4, [])]
    L1, _, _ = m.list_schedule(tasks, 1)
    L2, _, _ = m.list_schedule(tasks, 2)
    assert L1 == 12 and L2 == 8


def _campus():
    """The twelve-system network and the tests that need a crew, read without the chapter's common.py."""
    from homayoun import data
    sy, nw = data.reg("ready65.systems"), data.reg("ready65.network")
    T = []
    for i in sy["ids"]:
        T.append((f"pre_{i}", nw["pre_days"][i], []))
        pr = [f"pre_{i}"] + [f"rev_{a}" for a, b in sy["supplies"] if b == i]
        if i in nw["witness_slot_day"]:
            T.append((f"wait_{i}", nw["witness_slot_day"][i], []))
            pr.append(f"wait_{i}")
        T += [(f"test_{i}", nw["test_days"][i], pr), (f"rev_{i}", nw["review_days"][i], [f"test_{i}"])]
    T += [("itest", nw["integrated_test_days"], [f"rev_{i}" for i in sy["ids"]]), ("irev", nw["integrated_review_days"], ["itest"])]
    return T, {t[0] for t in T if t[0].startswith("test_") or t[0] == "itest"}


def _nobody_waits(tasks, crews, start, fin, need):
    """No crew stands idle while a ready test exists, and never more tests than crews."""
    ev = sorted(set(start.values()) | set(fin.values()))
    for t in ev:
        busy = sum(1 for n in need if start[n] <= t < fin[n])
        assert busy <= crews
        waits = [n for n, _, p in tasks if n in need and start[n] > t and all(fin[q] <= t for q in p)]
        assert not waits or busy == crews, (t, waits)


def test_no_crew_idle_while_a_test_is_ready():
    import random
    T, need = _campus()
    for R, L in ((1, 140), (2, 116), (3, 116)):
        z = m.list_schedule(T, R, crew_names=need)
        assert z[0] == L
        _nobody_waits(T, R, z[1], z[2], need)
    rng, best = random.Random(1), []
    for _ in range(200):
        for R in (1, 2):
            z = m.list_schedule(T, R, priority={t[0]: rng.random() for t in T}, crew_names=need)
            _nobody_waits(T, R, z[1], z[2], need)
            best.append(z[0]) if R == 1 else None
    assert 127 <= min(best) <= 142 <= max(best) <= 147


def test_handover_six_fields():
    p = os.path.join(ROOT, "companion", "ch65", "expected", "handover.json")
    d = json.load(open(p, encoding="utf-8"))
    assert len(d) >= 20
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["note"] and v["source"] and v["retrieved"], k
        assert v["tag"] in ("a", "b", "c", "m"), k


# --- rewrite (v5): the puzzle and the lessons ---------------------------------------------------
def _puzzle(p=0.3):
    before, after, g, t = 3 * p * 1, 4 * p * 3, 1.0, 0.5
    rep = 7 * p * 0.5
    return {"score": 3 + before + after + rep + g, "now": before + after + rep + g, "all": 7 * t + rep + g, "after": 4 * t + before + rep + g}


def test_puzzle_plans_by_hand():
    d = _puzzle()
    assert [round(d[k], 2) for k in ("score", "now", "all", "after")] == [9.55, 6.55, 5.55, 4.95]
    assert abs(0.7 ** 7 - 0.0824) < 1e-4
    low = _puzzle(0.15)
    assert low["now"] < low["after"] < low["all"]


def test_look_leaves_the_mean_and_pays_only_if_it_can_change_the_action():
    p, s, a, lt = 0.80, 0.75, 0.10, 0.06
    clean = p + (1 - p) * (1 - s)
    assert abs(clean * (p / clean) + (1 - clean) * 0 - p) < 1e-12
    look = lt + (1 - p) * ((1 - s) + s * a)
    assert abs(look - 0.125) < 1e-9 and look < 1 - p < lt + (1 - p)
    x = lt / (s * (1 - a))
    assert abs(lt + x * ((1 - s) + s * a) - x) < 1e-12


def test_common_part_two_directions():
    e, q = [0.04, 0.05, 0.10, 0.07], 0.04
    ind = 1.0
    com = 1 - q
    for x in e:
        ind *= 1 - x
        com *= (1 - x) / (1 - q)
    assert com > ind > 0.95 * ind
    assert q + (1 - q) * ((0.1 - q) / (1 - q)) ** 2 > 0.1 ** 2


def test_generated_shares_and_exercises_are_present():
    import os
    root = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
    for f in ("_65-gen-firm.qmd", "_65-gen-valid.qmd", "_65-gen-handover.qmd", "_65-x-exercises.qmd"):
        assert os.path.getsize(os.path.join(root, "chapters", "65", f)) > 500
