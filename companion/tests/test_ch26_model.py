"""Chapter 26 model tests (hand-checked closed forms)."""
import math

from homayoun.chapters import load

m = load(26, "model")


def test_mean_chords():
    assert m.mean_chord("slab", 1.0) == 2.0
    assert m.mean_chord("cyl", 1.0) == 2.0
    assert abs(m.mean_chord("sphere", 3.0) - 4.0) < 1e-12


def test_slab_collision_limits():
    assert abs(m.p_slab(1e-6) - 2e-6) < 1e-9
    assert abs(m.p_slab(50.0) - 1.0) < 1e-12


def test_gold_foil_g_matches_chapter18():
    # consistency (NOT independence) check against Chapter 18's own program:
    # both evaluate (1 - 2 E3(tau)) / (2 tau) with the same Sigma_a
    n = 19.32 * 6.02214076e23 / 196.96657
    sa = n * 98.65e-24
    g = m.g_from_xs("slab", 25e-4, sa)
    assert abs(g - load(18, "model").g_thermal_slab(sa * 25e-4)) < 1e-9


def test_thick_limit_g():
    sa = 100.0
    g = m.g_from_xs("slab", 1.0, sa)
    assert abs(g - 1.0 / (2.0 * sa)) / g < 1e-3


def test_g_decreases_with_size():
    gs = [m.g_from_xs("cyl", r, 20.0) for r in (0.01, 0.04, 0.16)]
    assert gs[0] > gs[1] > gs[2]


def test_robin_beta_black():
    assert abs(m.boundary_beta(1.0, 0.16525) - 1.0 / (2 * 0.16525)) < 1e-12


def test_depression_between_zero_and_one():
    f = m.depression_cyl(0.6, 1.0, 0.16525, 3.047)
    assert 0.0 < f < 1.0


def test_delivered_fraction_limits():
    lam = m.decay_const(3600.0)
    assert abs(m.delivered_fraction(lam, 0, 1e9, 0, 0.0) - 1.0) < 1e-9
    short = m.delivered_fraction(lam, 0, 10.0, 0, 0.0)
    assert abs(short - lam * 10.0) / short < 0.01


# ---- hand-over contract (D-929, D-932): six fields, authored tags -------------------------
import json
import os

_HO = os.path.join(os.path.dirname(__file__), "..", "ch26", "expected", "handover.json")
_FIELDS = {"value", "unit", "note", "tag", "source", "retrieved"}


def _handover():
    with open(_HO, encoding="utf-8") as fh:
        return json.load(fh)


def test_handover_carries_six_fields_everywhere():
    h = _handover()
    assert len(h) >= 78
    for k, v in h.items():
        assert set(v) == _FIELDS, k
        for f in ("note", "source", "retrieved", "unit"):
            assert isinstance(v[f], str) and v[f].strip(), (k, f)
        assert v["tag"] in ("a", "b", "c", "m"), k
        assert isinstance(v["value"], float), k


def test_handover_tags_are_authored_not_inferred():
    h = _handover()
    b_keys = sorted(k for k, v in h.items() if v["tag"] == "b")
    # only the ANL BOL group fluxes are benchmark data; no model result and no f
    assert b_keys == ["position.flux_trap_average.phi2", "position.flux_trap_centre.phi2",
                      "position.in-core_fuel_avg.phi2"]
    # D-936: c = a value the book chooses (teaching f, A-100 and A-503 flux values), m = a result
    # (the trap f = 23 and the trap-centre f = 35 are the book's own Monte Carlo: m since 2026-12-23)
    # the program computes (every shield, target, capacity and demand key, the phi_th conversions,
    # the Chapter 10 reflector profile values); each m note names its tag c input
    c_keys = sorted(k for k, v in h.items() if v["tag"] == "c")
    assert c_keys == ["position.graphite_row.f", "position.graphite_row.phi_th",
                      "position.in-core_fuel_avg.f", "position.pneumatic_tube.f",
                      "position.pneumatic_tube.phi_th"]
    for k, v in h.items():
        if v["tag"] == "m":
            assert "tag c" in v["note"], k
    for k in ("position.graphite_row.phi2", "position.reflector_pitch_4.phi2",
              "position.reflector_pitch_5.phi2", "position.flux_trap_average.phi_th",
              "shield.Au_foil_25_um.G_th", "shield.Co_wire_R_0_5_mm.G_th", "capacity.Lu-177.per_cycle_GBq"):
        assert h[k]["tag"] == "m", k
    assert h["position.graphite_row.phi2"]["source"].startswith("Chapter 10 two-group model")


def test_handover_capacity_and_demand_notes_state_their_basis():
    h = _handover()
    for iso, mass in (("Lu-177", "10 mg"), ("I-131", "20 g"), ("Cu-64", "500 mg")):
        for q in ("per_capsule_GBq", "per_cycle_GBq"):
            note = h[f"capacity.{iso}.{q}"]["note"]
            assert mass in note and "delivery" in note, (iso, q)
    for k, v in h.items():
        if k.startswith("demand.") and "Ch_25_week" in k:
            assert "A-487" in v["note"] and "NOT a demand" in v["note"], k
        if k.startswith("demand.") and "Ch_5_basis" in k:
            assert "modelled clinical demand" in v["note"], k
    assert not any("doses_wk" in k for k in h)             # D-932b: no magnitude in a key name
    assert "WARNING" in h["shield.Lu2O3_pellet_80_Lu-176.G_th_1v_comparison_only"]["note"]


# ---- Lu2O3 pellets: Sigma_a sums EVERY absorber (Lu-175 and O), checked on EACH body -----
def _common():
    return load(26, "common")


def test_natural_lu_pellet_sums_over_all_absorbers():
    c = _common()
    x = c.lu_pellet_xs(c.LU176_NATURAL)
    # Lu-175 carries 27.7 % of the natural pellet's thermal absorption, Sigma_a is 38.3 % above Lu-176 alone
    assert abs(x["share_other"] - 0.277) < 0.001
    assert abs(x["sa"] / x["sa176"] - 1.3831) < 0.001
    # second data route: n_Lu x the element datum (Sears 74 b) agrees to 0.3 %
    n_lu = x["n176"] / c.LU176_NATURAL
    elem = n_lu * c.element_xs("Lu", "sigma_a") * c.BARN
    assert abs(x["sa"] / elem - 1.0) < 0.003


def test_lu176_dominance_claim_is_body_specific():
    c = _common()
    shares = {th: c.lu_pellet_xs(th)["share_other"] for th in (c.LU176_NATURAL, 0.6, 0.8)}
    assert shares[0.6] < 0.01 and shares[0.8] < 0.01        # true for the enriched pellets
    assert shares[c.LU176_NATURAL] > 0.25                  # false for the natural one


def test_lump_with_no_background_is_the_single_absorber_formula():
    import numpy as np
    e = np.logspace(-2, 2, 400)
    sc = 50.0 / (1.0 + (e / 0.1) ** 2)
    st = sc + 6.0
    a = m.lump_rate_factor(e, 1.0 / e, sc, st, 1e21, "cyl", 0.04, 1e-2, 1e2)
    b = m.lump_rate_factor(e, 1.0 / e, sc, st, 1e21, "cyl", 0.04, 1e-2, 1e2, 0.0, 0.0)
    assert a == b
    # an extra absorber can only lower the shielded rate (the thin rate is unchanged)
    c_ = m.lump_rate_factor(e, 1.0 / e, sc, st, 1e21, "cyl", 0.04, 1e-2, 1e2, 2.0, 0.1)
    assert c_[0] == a[0] and c_[1] < a[1]


def test_handover_lu_capacity_uses_every_absorber():
    h = _handover()
    # first draft: 79647.7 GBq, with F_inc = 1.2156 from the diffusion condition (impossible: a
    # sink cannot raise the flux) and activity taken proportional to the rate; now the real length
    # (l_finite.py) and Chapter 25's two-step solution at the reduced rate
    cap = h["capacity.Lu-177.per_cycle_GBq"]["value"]
    assert abs(cap / 82322.0 - 1.0) < 0.005
    note = h["capacity.Lu-177.per_cycle_GBq"]["note"]
    assert "summed over Lu-176, Lu-175 and O" in note and "natural-material" not in note
    assert "retired Lu-176-only" in note
    for k in ("demand.I-131_Ch_5_basis.GBq_per_cycle", "demand.Cu-64_Ch_5_basis.GBq_per_cycle"):
        assert "Chapter 5 clinical chain" not in h[k]["source"]


def test_finite_cylinder_g_exceeds_infinite_and_chord_is_4v_over_s():
    pc, chord = m.p_collide_finite_cyl(0.6, 4.282, 0.27)
    vol, surf = math.pi * 0.6 ** 2 * 4.282, 2 * math.pi * 0.6 * 4.282 + 2 * math.pi * 0.6 ** 2
    assert abs(chord - 4 * vol / surf) / chord < 0.01
    g_fin, _ = m.g_finite_cyl(0.6, 4.282, 0.07325, 0.199223)
    assert g_fin > m.g_from_xs("cyl", 0.6, 0.07325, 0.199223)


# ---- the return picture (2026-12-23) --------------------------------------------------------
def test_incident_flux_never_exceeds_the_undisturbed_flux():
    c = _common()
    for r in (0.005, 0.02, 0.04, 0.3, 1.0):
        ret = c.return_number(r)
        assert ret > 0.0
        for p in (0.01, 0.5, 1.0):
            assert 0.0 < m.incident_factor(p, ret) < 1.0
    h = _handover()
    for t in ("Lu", "Te", "Cu"):
        g, f, s_ = (h[f"target.{t}.{q}"]["value"] for q in ("G_th", "F_inc", "S"))
        assert 0.0 < f < 1.0 and abs(g * f - s_) < 1e-9


def test_diffusion_return_number_is_the_robin_condition():
    # 1/(1 + P r) with r = L K0/(4 D K1) - 1/2 equals phi_s/phi_0 x 1/(1 - P/2) of the Robin model
    for r in (0.3, 0.6, 1.0):
        for p in (0.1, 0.9):
            a = m.incident_factor(p, m.return_number_diffusion(r, 0.16525, 3.047))
            b = m.depression_cyl(r, p, 0.16525, 3.047) * m.incident_over_surface(p)
            assert abs(a - b) < 1e-12
    assert m.return_number_diffusion(0.04, 0.16525, 3.047) < 0.0        # where diffusion fails


def test_reversed_monte_carlo_gives_the_chain_for_a_gold_wire():
    import numpy as np
    c = _common()
    w = c.water_two_group()
    sa, ss, r = 5.827, 0.45, 0.025
    pa = m.g_from_xs("cyl", r, sa, ss) * sa * 2 * r
    chain = m.g_from_xs("cyl", r, sa, ss) * m.incident_factor(pa, c.return_number(r))
    n = 40000
    ok = m.mc_born_inside([(0.0, 0.0)], r, math.inf, np.full(n, sa), np.full(n, ss), True,
                          w["D2"], w["Sa2"], np.random.default_rng(3))
    assert abs(float(ok.mean()) - chain) < 0.01


def test_pair_system_and_far_limit():
    one = m.incident_factor(0.9, 1.3)
    near = m.solve_incident([(0, 0), (2.2, 0)], 0.6, 0.9, 1.3, 0.16525, 3.047)
    far = m.solve_incident([(0, 0), (60.0, 0)], 0.6, 0.9, 1.3, 0.16525, 3.047)
    assert abs(near[0] - near[1]) < 1e-12 and near[0] < one
    assert abs(far[0] - one) < 1e-6


def test_puzzle_budget_closes():
    p = load(26, "l_puzzle")
    q = p.results()
    one, two = q["one"], q["two"]
    assert abs(two["got"] / one["got"] - 1.657) < 0.005
    assert 1.9 < q["apart"] / one["got"] < 2.0


# ---- faults found on 2026-12-23 stay fixed ----------------------------------------------------
def test_thermal_scattering_of_cobalt_is_the_measured_value_not_the_resonance_tail():
    # the Breit-Wigner tail with sqrt(E0/E) on the scattering part gave 860 b in total at 0.0253 eV
    import numpy as np
    res = load(26, "l_resonance")
    e, cap, tot, _ = res.curves("Co-59", upper=1.0e4)
    c0, t0 = np.interp(0.0253, e, cap), np.interp(0.0253, e, tot)
    assert abs(c0 / 37.18 - 1.0) < 0.02
    assert 3.0 < t0 - c0 < 9.0
    assert e[0] <= 1.0e-5                       # a grid from 1 meV loses 0.5 % of the thermal captures


def test_real_targets_catch_more_than_infinitely_long_ones():
    path = os.path.join(os.path.dirname(_HO), "finite.json")
    with open(path, encoding="utf-8") as fh:
        fin = json.load(fh)
    h = _handover()
    for k, v in fin.items():
        assert v["g_real"] > v["g_long"] and v["s_real"] > v["s_long"], k
        assert 0.9 < v["mutual_real"] < 1.0, k
        assert abs(h[f"target.{k}.S"]["value"] - v["s_real"]) < 1e-9, k
        assert abs(h[f"target.{k}.array4"]["value"] - v["mutual_real"]) < 1e-9, k
        assert "mm long" in h[f"target.{k}.S"]["note"], k


def test_capacity_is_whole_batches_of_twelve_capsules():
    h = _handover()
    for iso, nb in (("Lu-177", 5), ("I-131", 6), ("Cu-64", 13)):
        q = h[f"capacity.{iso}.per_cycle_GBq"]["value"] / h[f"capacity.{iso}.per_capsule_GBq"]["value"]
        assert abs(q - 12 * nb) < 1e-6, iso


def test_wall_ratio_uses_every_absorber_of_the_target():
    c = _common()
    sa_wall = 6.026e22 * c.sigma("Al-27", "sigma_a") * c.BARN
    area = math.pi * (0.705 ** 2 - 0.605 ** 2)
    te = load(26, "l_capacity").target("Te")
    target = te["sa"] * math.pi * 0.6 ** 2 * m.g_from_xs("cyl", 0.6, te["sa"], te["ss"])
    assert abs(sa_wall * area / target - 0.073) < 0.002


# ---- round two, 2026-12-23: what the three reviews found ----------------------------------------
def test_rational_form_is_low_in_the_middle_and_high_only_for_thin_slabs():
    # base: the exact value. Slab -15.4 % at x = 3, cylinder -18.1 % at 1.9, sphere -19.0 % at 1.7
    def err(shape, x):
        size = {"slab": 0.5, "cyl": 0.5, "sphere": 0.75}[shape]          # mean chord 1 cm
        return 100.0 * (1.0 / (1.0 + x) / m.g_from_xs(shape, size, x) - 1.0)
    assert abs(err("slab", 3.0) + 15.4) < 0.1
    assert abs(err("cyl", 1.9) + 18.1) < 0.1
    assert abs(err("sphere", 1.7) + 19.0) < 0.1
    assert 0.0 < err("slab", 0.05) < 1.2
    assert err("cyl", 0.05) < 0.0 and err("sphere", 0.05) < 0.0


def test_wall_takes_more_when_every_return_is_counted():
    import numpy as np
    dep = load(26, "l_depression")
    q = m.mc_wall(0.6, 0.605, 0.705, 0.0732, 0.01392, dep.D2, dep.SA2, 60000, np.random.default_rng(5))
    assert abs(100 * q["first"] - 0.24) < 0.03
    assert abs(100 * q["all"] - 0.90) < 0.12
    empty = m.mc_wall(0.6, 0.605, 0.705, 0.0732, 0.0, dep.D2, dep.SA2, 5000, np.random.default_rng(5))
    assert abs(empty["all"]) < 1e-12                    # no absorption in the wall, no loss


def test_place_factors_stand_beside_the_capacity_not_in_it():
    h = _handover()
    a, b = h["capacity.place_2x2.this_model"], h["capacity.place_2x2.anl_peak"]
    assert abs(a["value"] - 1.355) < 0.002 and abs(b["value"] - 1.2765) < 0.002
    for q in (a, b):
        assert "not contained" in q["note"].lower()
    assert len(h) == 81
    # the capacity itself keeps the trap MEAN flux
    assert abs(h["capacity.Lu-177.per_cycle_GBq"]["value"] - 82320) < 30


def test_puzzle_split_of_the_missing_part_has_the_same_sum_in_both_orders():
    path = os.path.join(os.path.dirname(_HO), "l_puzzle.txt")
    text = open(path, encoding="utf-8").read()
    total = float(text.split("missing from twice, 4 cm rods .... ")[1].split("=")[1].split("GBq")[0])
    part = [float(x.split("=")[1].split("GBq")[0]) for x in text.split("missing from twice, 4 cm rods")[1].split("\n")[1:9]
            if "of it" in x]
    first, second = part[:3], part[3:6]
    assert abs(sum(first) - total) < 0.3 and abs(sum(second) - total) < 0.3
    assert min(first) == min(second)                    # resonance is the smallest part in both


def test_example_one_chain_has_f_inc_on_the_thermal_part_only():
    path = os.path.join(os.path.dirname(_HO), "we1.txt")
    text = open(path, encoding="utf-8").read()
    r = float(text.split("thermal part only ..")[1].split("\n")[0].strip(" ."))
    assert abs(r - (0.602 * 0.838 * 0.970 + 0.398 * 0.144)) < 0.002
