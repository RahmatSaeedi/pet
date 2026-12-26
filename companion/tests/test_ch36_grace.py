"""Chapter 36: grace time of the pool, the power-reactor comparison and the
source of the bare fuel element."""
from homayoun.chapters import load

dec = load(36, "l_e_dec")
cmp_ = load(36, "l_e_compare")
hz = load(36, "l_c_hazard")
DAY = 86400.0


def test_heat_needed_by_hand():
    d = dec.pool()
    assert abs(d["rho"] * d["V"] / 1e3 - 198.6) < 0.1
    assert abs(dec.heat_needed(d) / 1e9 - 198.6 * 4.18 * 62 / 1e3) < 0.1
    assert d["above_core"] == 8.5


def test_longer_history_and_rack_shorten_the_time():
    E = dec.heat_needed(dec.pool())
    t = [dec.time_for_energy(E, k, r) / DAY for k, r in
         (("one", False), ("eq", False), ("eq", True))]
    assert t[0] > t[1] > t[2]
    assert abs(t[0] - 121.4) < 0.5 and abs(t[1] - 38.0) < 0.2 and abs(t[2] - 23.6) < 0.2


def test_two_routes_to_the_one_cycle_time():
    E = dec.heat_needed(dec.pool())
    assert abs(dec.time_for(E) / dec.time_for_energy(E) - 1) < 2e-3


def test_loss_keeps_the_pool_below_boiling():
    assert dec.with_loss("eq", True)[1] < 100.0


def test_power_reactor_minutes():
    # 100 kg/MW x 4.18 kJ/(kg K) x 62 K = 25.9 s of full power, about 20 min
    assert 18 < cmp_.fps_time(25.9) / 60 < 22


def test_bare_element_is_chapter_32_value():
    assert abs(hz.bare_element(1.0) - 717.7) < 0.5
    assert abs(hz.bare_element(1.0) / hz.bare_element(2.0) - 4.0) < 1e-9


# ------------------------------------------------ round two: second routes
sec = load(36, "l_e_second")
cult = load(36, "l_h_culture")


def test_other_decay_data_give_nearly_the_same_times():
    a, b = sec.ans_times()                    # ANS-5.1-1979 groups
    assert abs(a - 37.1) < 0.2 and abs(b - 23.3) < 0.2


def test_hand_route_for_the_equilibrium_core():
    E = dec.heat_needed(dec.pool())
    P30 = float(dec.core_ratio(30 * DAY, "eq")[0]) * 1e7
    t = 30 + (E - dec.energy_at(30 * DAY, "eq")) / P30 / DAY
    assert abs(t - 37.4) < 0.1


def test_level_falls_slowly_after_boiling():
    d = dec.pool()
    metre = d["rho_b"] * d["A"] * d["hfg"]
    assert abs(metre / 1e9 - 51.9) < 0.1
    t = dec.time_for_energy(dec.heat_needed(d) + metre, "eq", True) / DAY
    assert 68 < t < 70


def test_one_crew_against_two_keeps_the_valves_own_cause():
    row = [r for r in cult.grid()[2] if r[0] == 5e-3 and r[1] == 0.1][0]
    assert abs(row[3] - (0.0135 ** 2 + 0.0015)) < 1e-9
    assert abs(row[4] - (0.014 ** 2 + 0.001)) < 1e-9
    assert abs(row[3] / row[4] - 1.4) < 0.02
