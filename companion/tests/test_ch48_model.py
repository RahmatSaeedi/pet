r"""Chapter 48 model tests (hand-checked closed forms and the published hand-over)."""
import json
import math
import os

from homayoun.chapters import load
from homayoun.report import ROOT

m = load(48, "model")


def test_energy_balance_and_exchanger_limits():
    assert abs(m.delta_T(5.0e6, 100.0, 4180.0) - 5.0e6 / (100.0 * 4180.0)) < 1e-12
    assert abs(m.mass_flow(5.0e6, m.delta_T(5.0e6, 100.0, 4180.0), 4180.0) - 100.0) < 1e-9
    assert abs(m.lmtd_counter(60.0, 40.0, 25.0, 35.0) - 10.0 / math.log(25.0 / 15.0)) < 1e-12
    # counterflow limits: Cr = 1 gives NTU/(1+NTU), Cr = 0 gives 1 - exp(-NTU)
    assert abs(m.eff_counter(1.0, 1.0) - 0.5) < 1e-12
    assert abs(m.eff_counter(1.0, 0.0) - (1.0 - math.exp(-1.0))) < 1e-12
    assert abs(m.ntu_counter(m.eff_counter(1.7, 0.6), 0.6) - 1.7) < 1e-12
    assert m.eff_counter(1.2, 0.5) > m.eff_parallel(1.2, 0.5)


def test_pressure_waves_and_coastdown():
    a_rigid = math.sqrt(2.2e9 / 1000.0)
    assert abs(m.wave_speed(2.2e9, 1000.0, 0.3, 1e30, 0.006) - a_rigid) < 1e-6
    assert m.wave_speed(2.2e9, 1000.0, 0.3, 193e9, 0.006) < a_rigid
    assert abs(m.joukowsky(998.0, 1100.0, 1.5) - 998.0 * 1100.0 * 1.5) < 1e-9
    assert abs(m.critical_closure_time(60.0, 1100.0) - 120.0 / 1100.0) < 1e-12
    assert abs(float(m.hyp_flow_ratio(m.time_to_ratio(0.25, 8.0), 8.0)) - 0.25) < 1e-12


def test_drain_and_siphon():
    a = m.area_circle(0.2)
    A = 24.0
    t = m.torricelli_time(A, a, 2.0, 0.5, 2.5)
    assert abs(t - A / a * math.sqrt(2 * 3.5 / m.G) * (math.sqrt(2.0) - math.sqrt(0.5))) < 1e-9
    assert abs(m.torricelli_flow(a, 4.0, 0.0) - a * math.sqrt(2 * m.G * 4.0)) < 1e-12
    assert abs(m.siphon_crest_pressure(101325.0, 998.0, 2.0, 0.0, 1.0) - (101325.0 - 998.0 * m.G * 2.0)) < 1e-9
    z = m.max_crest_height(101325.0, 4246.0, 998.0, 2.0, 1.0)
    assert abs(m.siphon_crest_pressure(101325.0, 998.0, z, 2.0, 1.0) - 4246.0) < 1e-6


def test_tank_factors_and_half_space():
    lam, tau = 0.09722, 60.0
    plug, mix = m.plug_flow_factor(lam, tau), m.mixed_tank_factor(lam, tau)
    assert abs(plug - math.exp(-lam * tau)) < 1e-15 and abs(mix - 1.0 / (1.0 + lam * tau)) < 1e-15
    assert abs(m.tanks_in_series_factor(lam, tau, 1) - mix) < 1e-15
    assert abs(m.tanks_in_series_factor(lam, tau, 10 ** 6) / plug - 1.0) < 3e-5   # error is (lam tau)^2/(2N)
    assert mix > m.tanks_in_series_factor(lam, tau, 8) > plug      # Jensen: more cells, closer to plug
    assert abs(m.semi_infinite_flux(2.0, 0.05) - 20.0) < 1e-12


def test_buoyancy():
    assert abs(m.reduced_gravity(990.0, 990.0)) < 1e-15
    B = m.buoyancy_flux(4.2e-4, 1.0e5, 990.0, 4180.0)
    assert abs(m.plume_velocity(2 * B, 3.0, 4.0) / m.plume_velocity(B, 3.0, 4.0) - 2 ** (1 / 3)) < 1e-12
    assert abs(m.richardson(0.05, 1.0, 0.05) - 20.0) < 1e-12


def test_handover_schema_and_values():
    path = os.path.join(ROOT, "companion", "ch48", "expected", "handover.json")
    d = json.load(open(path, encoding="utf-8"))
    assert len(d) == 27
    for k, v in d.items():
        assert set(v) == {"value", "unit", "note", "tag", "source", "retrieved"}, k
        assert v["tag"] in ("a", "b", "c", "m")
        assert v["note"] and v["source"] and v["retrieved"]
    assert abs(d["balance.loop_temperature_rise"]["value"] - 8.674) < 1e-3
    assert d["exchanger.plates_required"]["value"] == 247
    assert abs(d["hammer.wave_speed"]["value"] - 1187.95) < 1e-2
    assert "LOWER bound" in d["n16.surface_kerma_per_concentration"]["note"]
    assert abs(d["hammer.joukowsky_rise"]["value"] / 4.6356e6 - 1) < 1e-3      # rho a v at the pipe speed 3.93 m/s
    assert abs(d["boiloff.energy_to_uncover"]["value"] / 3.1804e11 - 1) < 1e-3  # 200 m3 water, 2 m already lost
    assert "BOIL-OFF" in d["boiloff.energy_to_uncover"]["note"]
    assert "flywheel.rim_hoop_stress" not in d
    # a solid disc is stressed most at its centre: (3 + nu)/8 rho v^2
    assert abs(d["flywheel.centre_stress"]["value"] / 14.96e6 - 1) < 2e-3
    # gradient Richardson number, by hand: 9.81*0.0073*0.2/0.05^2 (g' = 0.0716 m/s2)
    assert abs(d["layer.gradient_richardson_number"]["value"] / (0.0716 * 0.2 / 0.05 ** 2) - 1) < 5e-3
    assert abs(d["layer.holding_power"]["value"] / 10520.0 - 1) < 2e-3


def test_siphon_breaker_against_the_read_points():
    """Points of Figure 3 are fractions of 3.35 m; our run stays within the band the chapter prints."""
    exp = {30: 0.480, 35: 0.295, 40: 0.230, 45: 0.180, 50: 0.130, 55: 0.110}
    la = load(48, "l_a")
    assert la.Z_HOLE == 3.35
    diff = {D: (la.Z_HOLE - la.breaker_run(D / 1e3)) / (e * la.Z_HOLE) - 1 for D, e in exp.items()}
    assert min(diff.values()) > -0.13 and max(diff.values()) < 0.49
    assert diff[30] > 0.25 and abs(diff[50]) < 0.10


def test_puzzle_one_cause_at_a_time():
    """NPSH available of the training loop, by hand from 1 atm, 70 C and the stated losses."""
    def avail(pv_kpa, rho, z, loss):
        return (101325.0 - pv_kpa * 1e3) / (rho * m.G) + z - loss
    before, after = avail(31.20, 977.7, 2.0, 2.65), avail(31.20, 977.7, -2.0, 2.65)
    assert abs(before - 6.66) < 0.02 and abs(after - 2.66) < 0.02
    assert before > 4.0 > after
    assert avail(3.17, 997.0, -2.0, 2.76) > 4.0        # cold water alone
    assert avail(31.20, 977.7, -2.0, 1.04) > 4.0       # short pipe alone
    # one assumption changed at a time: required head, suction loss, water temperature
    changes = [(3.0, 1.0, 31.20, 977.7), (5.0, 1.0, 31.20, 977.7), (4.0, 0.75, 31.20, 977.7), (4.0, 1.25, 31.20, 977.7),
               (4.0, 1.0, 25.04, 980.5), (4.0, 1.0, 38.60, 974.8)]
    for need, k, pv, rho in changes:
        assert avail(pv, rho, 2.0, 2.65 * k) > need > avail(pv, rho, -2.0, 2.65 * k)
        assert avail(3.17, 997.0, -2.0, 2.76 * k) > need
    assert avail(31.20, 977.7, -2.0, 1.04) < 5.0       # the short pipe does not survive a need of 5 m
    assert avail(38.60, 974.8, -2.0, 1.04) < 4.0       # nor water of 75 C
    txt = open(os.path.join(ROOT, "companion", "ch48", "expected", "l_a_puzzle.txt"), encoding="utf-8").read()
    for s in ("6.66", "2.66", "5.28", "4.28"):
        assert s in txt
