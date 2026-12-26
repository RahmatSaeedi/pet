"""Chapter 55 model tests: hand-checked closed forms and the published hand-over."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(55, "model")


def test_decay_time_hand_values():
    T = 1.0
    assert abs(m.time_to_reduce(T, 1024.0) - 10.0) < 1e-12
    assert abs(m.time_to_level(T, 8.0, 1.0) - 3.0) < 1e-12
    assert abs(m.decade_time(T) - math.log2(10.0)) < 1e-12
    assert abs(m.factor(2.0, 6.0) - 0.125) < 1e-15


def test_tank_filling_closed_form_and_limits():
    S, T, tf = 3.0, 10.0, 7.0
    lam = math.log(2.0) / T
    assert abs(m.tank_activity_filling(S, T, tf) - S * (1 - math.exp(-lam * tf)) / lam) < 1e-12
    assert abs(m.tank_activity_filling(S, 1e12, tf) / (S * tf) - 1.0) < 1e-4      # lambda t -> 0
    assert abs(m.tank_activity_filling(S, 1e-3, 1e3) / (S / (math.log(2) / 1e-3)) - 1.0) < 1e-9   # saturation
    assert abs(m.tank_activity_filling_numeric(S, T, tf, 4000) - m.tank_activity_filling(S, T, tf)) < 1e-9


def test_sum_of_fractions_and_bound():
    conc, lim, T = {"a": 100.0, "b": 4.0}, {"a": 1.0, "b": 1.0}, {"a": 1.0, "b": 10.0}
    t = m.mix_time(conc, lim, T)
    assert abs(m.sum_of_fractions(conc, lim, T, t) - 1.0) < 1e-9
    bound = max(T[k] * math.log2(len(conc) * conc[k] / lim[k]) for k in conc)
    assert t <= bound + 1e-9


def test_daughter_ratio_limits():
    Tp, Td = 1000.0, 1.0
    assert m.daughter_ratio(Tp, Td, 20.0) > 0.99      # a short-lived daughter reaches equilibrium in a few of its half-lives
    assert abs(m.daughter_ratio(Tp, Td, 1e9) - (math.log(2) / Td) / (math.log(2) / Td - math.log(2) / Tp)) < 1e-9


def test_drums_and_clearance_inverse():
    assert abs(m.drums_per_year(14, 60.0, 1.0, 200.0, 0.85, 50) - 247.0588235) < 1e-6
    assert abs(m.drums_per_year(14, 60.0, 4.0, 200.0, 0.85, 50) - 61.7647059) < 1e-6
    assert m.n_tanks(7 * 86400.0, 7 * 86400.0) == 2
    assert abs(m.clearance_concentration(10.0, 5.0) - 2.0) < 1e-15


def test_handover_schema_and_values():
    path = os.path.join(ROOT, "companion", "ch55", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert len(d) == 21
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m")
        assert v["note"] and v["source"] and v["retrieved"]
    assert all(v["tag"] == "m" for v in d.values())      # the book's own arithmetic on teaching inputs
    assert abs(d["dry_bin.drums_per_year_compacted"]["value"] - 61.7647059) < 1e-6
    assert abs(d["measurement.extra_half_lives"]["value"] - math.log2(1 + 1.645 * math.hypot(0.15, 0.10))) < 1e-12
    assert 0.505 < d["longlived.share_generators"]["value"] < 0.508
    assert abs(d["resin.replacement_interval_d"]["value"] - 504.0) < 1e-9


def test_cylinder_tends_to_a_point_and_absorption_lowers_it():
    assert abs(m.cylinder_over_point(0.29, 0.64, 30.0) - 1.0) < 1e-3
    assert m.cylinder_over_point(0.29, 0.64, 1.0, 3.0) < m.cylinder_over_point(0.29, 0.64, 1.0, 0.8) < 1.0


def test_batches_and_pulse_bracket_the_steady_inflow():
    T = 6586.2
    steady = m.tank_activity_filling(1.0, T, 604800.0)
    assert m.tank_with_batches(604800.0 / 5, T, [i * 86400.0 for i in range(5)], 604800.0) < steady < 604800.0


def test_puzzle_and_store_numbers_quoted_in_the_text():
    V = json.load(open(os.path.join(ROOT, "companion", "ch55", "expected", "checks.json"), encoding="utf-8"))
    P = V["P"]
    assert round(P["a"]["ten"], 1) == 32.3 and round(P["noco"]["ten"], 1) == 29.3
    assert round(P["a"]["d"]) == 112 and round(P["noco"]["h"], 1) == 27.2
    assert round(P["base"]["B3"], 3) == 0.625
    assert P["vary.0.50"][:2] == [True, True]          # barrel A above the level after ten half-lives
    assert P["vary.2.25"][:2] == [True, True] and P["vary.2.50"][:2] == [True, False]
    assert P["vary.1.10"][:2] == [True, True] and P["vary.1.25"][:2] == [True, False]
    assert round(V["bud_now"] / 1e6) == 1022 and round(V["bud_tot"] / 1e6) == 1283
    one = V["one"]                                      # single foils and generators against the smooth inflow
    assert round(one["foil"]["hi"] / 1e6) == 970 and round(one["foil"]["lo"] / 1e6) == 104
    assert round(one["gen"]["hi"] / 1e6) == 904 and round(one["gen"]["lo"] / 1e6) == 449
    assert abs(one["foil"]["mean"] / (V["bud"]["foil Co-58"]["A"] + V["bud"]["foil Co-57"]["A"]) - 1) < 1e-4
    q = P["pairs"]
    assert all(v["f"] + v["co"] > 1 for v in q.values())        # barrel A is above under every pair of levels
    assert q["scenario"]["co"] > q["scenario"]["f"] and q["one"]["co"] < q["one"]["f"]
    assert [round(q[k]["b0"], 2) for k in ("one", "scenario", "I.2", "I.1")] == [5.0, 0.18, 0.5, 0.5]
    assert [P[f"vary.{k}"][2] for k in ("2.50", "1.25", "1.50")] == [67, 69, 54]
    for q in V["rows"]:                                 # a sampling row prints its standard error and count
        assert (q["se"] is None) == (q["n"] is None)
        if q["se"]:
            assert abs(q["a"] - q["b"]) < 3 * q["se"]


def test_single_arrivals_ball_and_power_law():
    T, gap = 270.0, 365.25
    q = 0.5 ** (gap / T)
    assert abs(m.single_arrivals(1.0, T, gap, 10) - (1 - q ** 10) / (1 - q)) < 1e-12
    assert abs(m.mean_after_arrival(1.0, T, gap, 10) / m.stock(1.0 / gap, T, 10 * gap) - 1) < 1e-6
    assert abs(m.sphere_over_point_1m(1e-3, 2.0) - 0.25) < 1e-6                  # a small ball is a point
    assert abs(m.powerlaw_integral([1.0, 2.0, 4.0], [1.0, 0.25, 0.0625]) - 0.75) < 1e-12


def test_drum_photons_uncollided_part_and_vacuum():
    from homayoun import data
    nd = data.nuclear()
    w, a = nd["qc_ch30"]["photon_tables"], nd["air32"]
    o = m.drum_photons(0.29, 0.64, 0.32, (1.0,), w["energy_MeV"], w["water_mu_rho"], a["E_MeV"], a["mu_en_rho_cm2_g"], 0.55508, 40000, 7)[1.0]
    mu = 100 * 0.32 * math.exp(m._loglog(0.511, w["energy_MeV"], w["water_mu_rho"]))
    assert abs(o[0] - m.cylinder_over_point(0.29, 0.64, 1.0, mu)) < 4 * o[1]
    assert o[0] < o[2] < 1.0
    thin = m.drum_photons(0.29, 0.64, 1e-6, (1.0,), w["energy_MeV"], w["water_mu_rho"], a["E_MeV"], a["mu_en_rho_cm2_g"], 0.55508, 40000, 7)[1.0]
    assert abs(thin[2] - m.cylinder_over_point(0.29, 0.64, 1.0)) < 4 * thin[3] + 1e-4
