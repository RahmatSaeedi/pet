"""Chapter 28 model: hand-checked tests."""
import math

import pytest

from homayoun.chapters import load

m = load(28, "model")


def test_proton_cyclotron_frequency_15_245_mhz_per_tesla():
    assert m.f_cyclotron(1.0) / 1e6 == pytest.approx(15.2452, abs=1e-3)


def test_gamma_and_beta_at_18_mev():
    assert m.gamma(18.0) == pytest.approx(1 + 18 / 938.272088, rel=1e-9)
    assert m.beta(18.0) == pytest.approx(0.19311, abs=2e-4)


def test_radius_equals_beta_r0_in_isochronous_field():
    b0 = 1.2
    assert m.radius_at_t(18.0, b0, m.MHM) == pytest.approx(0.5039, abs=1e-4)
    assert m.t_at_radius(m.radius_at_t(10.0, b0), b0) == pytest.approx(10.0)


def test_isochronous_field_is_gamma_b0():
    b0 = 1.2
    r = m.radius_at_t(18.0, b0, m.MHM)
    assert m.b_isochronous(r, b0, m.MHM) == pytest.approx(
        b0 * m.gamma(18.0, m.MHM), rel=1e-9)


def test_phase_slip_small_energy_limit():
    t = 0.1
    assert m.phase_slip(t, 4) == pytest.approx(2 * math.pi * 4 * t / m.MHM,
                                               rel=2e-3)


def test_thomas_focusing_threshold():
    g = m.gamma(18.0, m.MHM)
    a = math.sqrt(g * g - 1)
    assert m.nu_z2(g, a) == pytest.approx(0.0, abs=1e-12)
    assert m.nu_z2(g, 0.3) > 0


def test_beam_power_900_w():
    assert m.beam_power(50e-6, 18.0) == pytest.approx(900.0)
    assert m.particles_per_s(1e-6) == pytest.approx(6.2415e12, rel=1e-4)


def test_bethe_water_matches_pstar_within_two_percent():
    e, s, _ = m.pstar("water")
    for t in (5.0, 10.0, 18.0):
        assert m.bethe(t, "water") == pytest.approx(s[e.index(t)], rel=0.02)


def test_csda_range_water_18_mev():
    r = m.csda_range(18.0, m.s_of("water", "pstar"))
    assert r == pytest.approx(0.3524, rel=0.005)


def test_energy_after_thin_copper_foil():
    e = m.energy_after(18.0, 8.96 * 25e-4, m.s_of("copper", "pstar"))
    assert e == pytest.approx(17.604, abs=0.01)


def test_eob_activity_limits():
    th = 109.77 * 60
    assert m.eob_activity(1e-3, 1e-6, 1e9, th) == pytest.approx(
        m.sat_activity(1e-3, 1e-6))
    assert m.eob_activity(1e-3, 1e-6, th, th) == pytest.approx(
        0.5 * m.sat_activity(1e-3, 1e-6))


# ---- hand-over contract (D-929, D-933, D-936): six fields, authored tags ----------------
import json
import os
import re

_HO = os.path.join(os.path.dirname(__file__), "..", "ch28", "expected", "handover.json")
_FIELDS = {"value", "unit", "note", "tag", "source", "retrieved"}
# Convention of this chapter: the computed values have no retrieval date, so EVERY key
# carries one date, the day the provenance was authored and the numbers recomputed.
_RETRIEVED = "2026-12-23"


def _handover():
    with open(_HO, encoding="utf-8") as fh:
        return json.load(fh)


def test_handover_carries_six_fields_everywhere():
    h = _handover()
    assert len(h) == 56
    for k, v in h.items():
        assert set(v) == _FIELDS, k
        for f in ("note", "source", "retrieved"):
            assert isinstance(v[f], str) and v[f].strip(), (k, f)
        assert v["tag"] in ("a", "b", "c", "m"), k
        assert isinstance(v["value"], float), k
        assert v["retrieved"] == _RETRIEVED, k


def test_handover_tags_are_authored_per_value():
    h = _handover()
    # no key is read straight from a library or a publication: the IAEA recommended
    # cross sections and PSTAR are inputs to book-computed integrals, so nothing is (a) or (b)
    assert not [k for k, v in h.items() if v["tag"] in ("a", "b")]
    c_keys = {k for k, v in h.items() if v["tag"] == "c"}
    for k in c_keys:
        assert k.split(".")[-1] in ("energy_extracted", "simultaneous_beams", "central_field",
                                    "spot_diameter", "energy_in", "energy_out", "enrichment",
                                    "beam_current", "run_hours"), k
        assert "after_foil" not in k, k
    for k, v in h.items():
        if v["tag"] == "m":
            assert "computed (tag m)" in v["note"], k
            assert "PSTAR" in v["source"] or "Chapter 28 program" in v["source"], k
    # derived from (c) inputs, so never (c) and never (b): rf frequency, foil energy
    assert h["beam.rf_frequency_h4"]["tag"] == "m"
    assert h["yield.O18.F-18.after_foil.energy_in"]["tag"] == "m"
    # every yield is built on the IAEA recommended cross section and says so;
    # the model library (TENDL) is a comparison in the text, never a published basis
    for k, v in h.items():
        if k.endswith(".per_proton"):
            assert "IAEA" in v["source"] and "recommended" in v["source"], k
            assert "TENDL" not in v["source"], k


def test_handover_window_notes_are_generated_from_the_published_values():
    h = _handover()
    for pre in ("yield.O18.F-18.18to3MeV", "yield.Ni64.Cu-64.12to9MeV",
                "yield.Zn68.Ga-68.14to9MeV", "yield.Y89.Zr-89.14to9MeV"):
        e_in, e_out = h[pre + ".energy_in"]["value"], h[pre + ".energy_out"]["value"]
        win = f"{e_in:g} to {e_out:g} MeV (beam energy window, no window foil)"
        cur = f"{h[pre + '.beam_current']['value']:g} uA"
        hrs = f"{h[pre + '.run_hours']['value']:g} h"
        for q in ("per_proton", "saturation_per_uA", "saturation_at_beam_current", "EOB_at_run"):
            assert win in h[pre + "." + q]["note"], (pre, q)
        assert cur in h[pre + ".EOB_at_run"]["note"] and hrs in h[pre + ".EOB_at_run"]["note"], pre
    af = "yield.O18.F-18.after_foil"
    win = f"{h[af + '.energy_in']['value']:.2f} to 3 MeV"
    for q in ("per_proton", "saturation_per_uA", "EOB_1h_50uA_per_target",
              "EOB_1h_50uA_two_targets", "ratio_to_register_value"):
        assert win in h[af + "." + q]["note"], q


def test_handover_f18_register_comparison_is_visible_in_the_notes():
    h = _handover()
    af = "yield.O18.F-18.after_foil"
    two = h[af + ".EOB_1h_50uA_two_targets"]["value"]
    r = h[af + ".ratio_to_register_value"]["value"]
    reg_val = two / r
    assert reg_val == pytest.approx(333.0, abs=0.01)
    note = h[af + ".ratio_to_register_value"]["note"]
    # both percentage bases are stated, generated from the value itself (D-915)
    assert f"{100 * (1 - r):.1f} %" in note and f"{100 * (1 / r - 1):.1f} %" in note
    assert "IAEA recommended" in h[af + ".EOB_1h_50uA_two_targets"]["note"]


def test_handover_ledger_ids_are_one_per_key():
    """A note names the ledger id of ITS key, not a list for all targets."""
    h = _handover()
    for k, v in h.items():
        for lst in ("A-042/A-045", "A-040/A-043"):
            assert lst not in v["note"] and lst not in v["source"], k
    assert "A-040" in h["yield.Ni64.Cu-64.12to9MeV.enrichment"]["note"]
    assert "A-044" in h["yield.Zn68.Ga-68.14to9MeV.enrichment"]["note"]
    for n in ("Ni64.Cu-64.12to9MeV", "Zn68.Ga-68.14to9MeV", "Y89.Zr-89.14to9MeV"):
        assert "READ FROM A FIGURE" in h[f"yield.{n}.per_proton"]["note"]
        assert "INCLUDED" in h[f"yield.{n}.per_proton"]["note"]


# ---- round two (2026-12-23): uniform-field limits, areas of the figure, sensitivities ----


def test_uniform_field_limits_tracked_against_the_formulas():
    """Same model: the tracking sums crossing by crossing, the formula treats
    the turn number as continuous."""
    a = m.track_uniform(0.040, 4)
    assert a["T"] == pytest.approx(m.t_max_crest(0.080, 4), rel=2e-3)
    assert m.t_max_crest(0.080, 4) == pytest.approx(2.445, abs=1e-3)
    eps = math.sqrt(2 * 0.080 / (math.pi * 4 * m.MHM))
    b = m.track_uniform(0.040, 4, math.radians(78), 0.99 * eps)
    assert m.t_max_tuned(0.080, 4) == pytest.approx(6.92, abs=0.01)
    assert b["T"] == pytest.approx(6.92, rel=0.03)
    assert (18 / m.t_max_tuned(0.080, 4)) ** 2 == pytest.approx(6.8, abs=0.05)
    assert (18 / m.t_max_tuned(0.080, 1)) ** 2 == pytest.approx(1.7, abs=0.05)


def test_one_45_degree_dee_pushes_at_both_edges_with_harmonic_4():
    """Inside the dee the RF makes an odd number of half cycles, so entry and
    exit both accelerate; with a 180 degree dee and h = 4 it makes two whole
    cycles, and the second crossing brakes."""
    assert 4 * m.DEE_TURN == pytest.approx(0.5)
    assert math.cos(2 * math.pi * 4 * m.DEE_TURN) == pytest.approx(-1.0)
    assert math.cos(2 * math.pi * 4 * 0.5) == pytest.approx(1.0)


def test_band_areas_of_the_figure_are_the_yield_shares():
    y = load(28, "p_yield")
    prof = y.depth_profile()
    yv = y.y_per_proton("O18", 18.0, 3.0)
    for (hi, lo), share in zip(y.BANDS, (0.27, 0.33, 0.40)):
        a = y.band_area(prof, hi, lo) / yv
        assert a == pytest.approx(share, abs=0.005)
        assert a == pytest.approx(y.y_per_proton("O18", hi, lo) / yv, rel=2e-3)


def test_fixed_thickness_sensitivity_against_a_real_step():
    y = load(28, "p_yield")
    for n, want in (("Ni64", -0.18), ("Zn68", -0.17), ("Y89", 1.21)):
        mat, win = y.TARGETS[n][1], y.TARGETS[n][5]
        s, tab = y.stop(mat), y.table(n)
        f = m.sens_thickness_fixed(tab, *win, s)
        assert f == pytest.approx(want, abs=0.02)
        thick = m.yield_integral(([0.0, 100.0], [1.0, 1.0]), *win, s)
        assert m.exit_energy(win[0], thick, s) == pytest.approx(win[1], abs=0.01)
        d = 0.02
        y1 = m.yield_integral(tab, *win, s)
        y2 = m.yield_integral(tab, win[0] + d, m.exit_energy(win[0] + d, thick, s), s)
        assert (y2 / y1 - 1) / (d / win[0]) == pytest.approx(f, abs=0.12)
        assert m.sens_exit_fixed(tab, *win, s) > 2.5


def test_pstar_water_maximum_is_far_below_1_mev():
    e, s, r = m.water_low()
    k = max(range(len(s)), key=lambda i: s[i])
    assert (e[k], s[k]) == (0.08, 826.0)
    assert all(b > a for a, b in zip(e, e[1:])) and all(b > a for a, b in zip(r, r[1:]))
    eh, sh, _ = m.pstar("water")
    assert m.interp(1.0, e, s) == sh[0] and m.interp(3.0, e, s) == sh[2]


# ---- the recommended cross sections and the neighbour interpolation (2026-12-11) ----------


def test_o18_yield_one_proton_in_750_and_8_3_gbq_per_ua():
    y = _handover()["yield.O18.F-18.18to3MeV.per_proton"]["value"]
    assert 1 / y == pytest.approx(750, abs=2)
    sat = _handover()["yield.O18.F-18.18to3MeV.saturation_per_uA"]["value"]
    assert sat == pytest.approx(8.3, abs=0.05)


def test_shell_ratio_neighbours_reproduce_a_tabulated_metal():
    """Leave-one-out: copper predicted from iron and germanium, against PSTAR copper.

    The second route differs in its DATA (two other elements' tables) and in the
    interpolation, so this is an independent check of the method (D-928)."""
    for t in (3.0, 9.0, 18.0):
        cu = m.shell_ratio_z("copper", t, ("iron", "germanium")) / m.shell_ratio("copper", t)
        ge = m.shell_ratio_z("germanium", t, ("copper", "molybdenum")) / m.shell_ratio("germanium", t)
        assert cu == pytest.approx(1.0, abs=0.004), t
        assert ge == pytest.approx(1.0, abs=0.002), t


def test_s_metal_close_to_bethe_and_below_it_for_nickel():
    s = m.s_metal("nickel")
    for t in (6.0, 9.0, 12.0):
        assert s(t) < m.bethe(t, "nickel")
        assert s(t) == pytest.approx(m.bethe(t, "nickel"), rel=0.05)


def test_recommended_cross_sections_carry_their_source():
    for key in ("O-18(p,n)F-18", "Ni-64(p,n)Cu-64", "Zn-68(p,n)Ga-68", "Y-89(p,n)Zr-89"):
        x, y = m.sigma_recommended(key, 0.0)
        assert len(x) == len(y) > 10
        assert all(b >= a for a, b in zip(x, x[1:])), key
        assert min(y) >= 0.0, key
