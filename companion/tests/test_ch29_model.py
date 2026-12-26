"""Chapter 29 model tests: values worked by hand, limits and conservation."""
import json
import math
import os
import re

import pytest

from homayoun import data
from homayoun.chapters import load
from homayoun.report import ROOT

m = load(29, "model")
s = load(29, "setup29")
T = load(29, "thermal")
F = load(29, "l29f")
C = load(29, "l29c")
G = load(29, "l29g")
D = load(29, "l29d")


def _handover():
    p = os.path.join(ROOT, "companion", "ch29", "expected", "handover.json")
    with open(p, encoding="utf-8") as fh:
        return json.load(fh)


def test_beam_power_and_peak():
    assert m.beam_power(50.0, 18.0) == pytest.approx(900.0)
    assert m.gaussian_peak_over_mean() == pytest.approx(2.0)


def test_foil_by_hand():
    # 25 um at 8.3 g/cm3 = 20.75 mg/cm2; S(Cu, 18 MeV) = 17.53 MeV cm2/g
    e1 = m.energy_after(18.0, s.foil_mass(), "copper")
    assert s.foil_mass() == pytest.approx(0.02075)
    assert 18.0 - e1 == pytest.approx(17.53 * 0.02075, rel=0.02)
    assert m.energy_after(18.0, 0.0, "copper") == 18.0


def test_range_of_the_slice_against_pstar():
    # PSTAR water CSDA: 18 MeV minus 10 MeV, from the same table's own column
    e, _, r = m.M28.pstar("water")
    diff = m.M28.interp(18.0, e, r) - m.M28.interp(10.0, e, r)
    assert m.rho_t(18.0, 10.0, "water") == pytest.approx(diff, rel=2e-3)


def test_yield_agrees_with_chapter_28():
    X = load(29, "c29ex")
    for el in ("Ni", "Zn", "Y"):
        assert X.ratio28(el) == pytest.approx(1.0, abs=2e-4)


def test_f18_against_the_iaea_yield_table():
    # IAEA table: 8.3 GBq/uA near 18 MeV for enriched water (Chapter 28)
    assert m.sat_per_uA(C.f18_yield(18.0)) == pytest.approx(8.3, rel=0.02)


def test_window_rule_holds_at_the_printed_energy():
    for el, (ei, _) in s.windows().items():
        assert D.ratio(el, ei) <= s.RULE["m_max"]
        assert D.ratio(el, ei + 0.1) > s.RULE["m_max"]


def test_ratio_after_hand():
    r = m.ratio_after(1e-3, 9.49, 1.1285, 2.0)
    k = math.log(2) * (1 / 1.1285 - 1 / 9.49)
    assert r == pytest.approx(1e-3 * math.exp(2 * k), rel=1e-9)


def test_purity_from_the_same_layer_ignores_the_current():
    a, b = D.case("Zn", i=5.0), D.case("Zn", i=50.0)
    assert a["el"] == pytest.approx(b["el"], rel=1e-12)


def test_layer_drop_is_half_of_the_passing_heat():
    assert m.layer_drop(4e5, 5e-5, 116.0) == pytest.approx(
        0.5 * 4e5 * 5e-5 / 116.0)


def test_two_by_two_hand_values():
    r = T.two_by_two(1149697.78, 0.01, 0.02, 0.002, 401.0, 26567.0)
    assert r["max"] == pytest.approx(32.2, abs=0.1)
    assert r["q_out"] == pytest.approx(r["q_in"], rel=1e-10)


def test_plate_without_spreading_is_the_1d_formula():
    r = T.plate_2d(1e6, 0.02, 0.02, 0.002, 401.0, 2.6e4, 10, 10)
    assert r["max"] == pytest.approx(T.one_d(1e6, 0.002, 401.0, 2.6e4))


def test_spreading_can_only_lower_the_top():
    z = F.zn_case()
    r = T.plate_2d(z["q_tot_peak"], 0.01, F.WCH, 0.002, 401.0, z["h"])
    g = T.plate_2d(z["q_tot_peak"], 0.01, F.WCH, 0.002, 401.0, z["h"],
                   sigma=0.0025)
    one = T.one_d(z["q_tot_peak"], 0.002, 401.0, z["h"])
    assert g["max"] < r["max"] < one


def test_chain_adds_up():
    z = F.zn_case()
    c = F.chain(z)
    assert c["ts"] == pytest.approx(25.0 + sum(c["steps"].values()))
    # current scales every step
    assert F.chain(F.zn_case(i_uA=40))["ts"] - 25 == pytest.approx(
        2 * (c["ts"] - 25))


def test_wall_of_the_water_target():
    # 863 W over 0.54 W/(cm2 K) x 8.67 cm2 = 184 K above 30 C
    w = C.wall()
    assert w["dT"] == pytest.approx(863.04 / (0.54 * 8.6708), rel=1e-4)
    # steam tables: 214.86 C at 21 bar, 212.38 C at 20 bar
    assert 20.0 < w["p_sat bar"] < 21.0


def test_saturation_curve():
    assert T.t_sat_c(1.01325) == pytest.approx(99.97, abs=0.05)
    assert T.p_sat_bar(T.t_sat_c(7.0)) == pytest.approx(7.0, rel=1e-6)


def test_enriched_mass():
    # 98 % Zn-68 has a molar mass near 67.94 against 65.38 g/mol
    t = G.target_mass_mg("Zn")
    assert t["factor"] == pytest.approx(67.94 / 65.38, rel=1e-3)
    assert t["inbeam"] == pytest.approx(t["rt"] * math.pi / 4, rel=1e-9)


def test_recovery_break_even():
    c = G.cost("Ni")
    k = G.cost_batch(c["mass"], c["price"], c["r_star"], c["proc"])
    assert k["with"] == pytest.approx(k["no_recovery"])


def test_recommended_tables_have_a_source():
    rec = data.nuclear()["cross_sections_recommended"]
    for k in ("Zn-67(p,n)Ga-67", "Zn-68(p,2n)Ga-67", "Zn-66(p,n)Ga-66",
              "N-14(p,a)C-11", "O-16(p,a)N-13", "Cu-nat(p,x)Zn-65"):
        t = rec[k]
        assert len(t["E_MeV"]) == len(t["xs_mb"]) > 30
        assert sorted(t["E_MeV"]) == t["E_MeV"]
        assert t["url"] and t["retrieved"] and t["tag"] in ("(a)", "(b)")


# ---------------------------------------------------------------- hand-over
def test_handover_schema_six_fields():
    h = _handover()
    assert len(h) == 69
    for k, v in h.items():
        assert set(v) == {"value", "unit", "note", "tag", "source",
                          "retrieved"}, k
        assert v["note"].strip() and v["source"].strip(), k
        assert v["tag"] in ("a", "b", "c", "m"), k
        assert v["retrieved"] == "2026-12-23", k


def test_handover_is_what_the_programs_give():
    fresh = load(29, "deliverables").build()
    for k, v in _handover().items():
        assert v["value"] == pytest.approx(fresh[k]["value"], rel=1e-9), k


def test_every_source_names_its_data_basis():
    for k, v in _handover().items():
        if k.startswith(("yield.", "window.", "purity.", "impurity.")):
            assert "IAEA" in v["source"], k
            assert "TENDL-2019, a model library" in v["source"], k
        if k.startswith("gas."):
            assert "IAEA" in v["source"] and "TENDL" not in v["source"], k


def test_generated_notes_agree_with_the_values():
    h = _handover()
    n = h["thermal.Zn.melting_current_bound"]
    past = (n["value"] / h["thermal.Zn.boiling_onset_current"]["value"]
            - 1) * 100
    got = float(re.search(r"([0-9.]+) % past", n["note"]).group(1))
    assert got == pytest.approx(past, abs=0.06)
    for p in ("Ni64.Cu64", "Zn68.Ga68", "Y89.Zr89"):
        ei, eo = (h[f"window.{p}.E_{x}"]["value"] for x in ("in", "out"))
        assert f"{ei:g}->{eo:g} MeV" in h[f"yield.{p}.EOB_at_run"]["note"]


def test_yields_against_the_iaea_tables():
    """Same cross sections, the IAEA's stopping powers and integration."""
    K = load(29, "checks")
    for (n, e), (v, ref) in K.yields().items():
        # the table prints 1.1 at 14 MeV: rounding alone is 4.5 %
        tol = 0.05 if ref < 2 else 0.02
        assert v == pytest.approx(ref, rel=tol), (n, e)


def test_finite_volumes_between_the_thin_plate_bounds():
    K = load(29, "checks")
    f = K.fin()
    z = F.zn_case()
    d = s.SPOT_MM / 1e3
    fv = T.plate_2d(z["q_tot_peak"], d, F.WCH, z["t_back"], s.K["Cu"],
                    z["h"], 30, 12)["max"]
    assert f["low"] < fv < f["high"]


def test_curve_near_the_threshold():
    """n = 1 is the chapter's own straight line; a larger n lowers sigma
    between the threshold and the first point and meets it at that point."""
    N = load(29, "l29i")
    from c29 import CH
    for el in ("Ni", "Zn", "Y"):
        f1, th, e1, y1 = N.sig_curved(el, 1)
        f2 = N.sig_curved(el, 2)[0]
        mid = .5 * (th + e1)
        key, rx, _ = CH[el]["p2n"]
        assert f1(mid) == pytest.approx(m.sigma_at(mid, key, rx), rel=0.02)
        assert f1(mid) == pytest.approx(y1 / 2)
        assert f2(mid) == pytest.approx(y1 / 4)
        assert f2(e1) == pytest.approx(y1) and f2(th - .1) == 0.0


def test_hand_sums_of_the_lessons():
    N = load(29, "l29i")
    # 4890 K (1/373.15 - 1/T): boiling point of water at one atmosphere
    assert N.psat_hand(100.0) == pytest.approx(1.013, rel=0.005)
    assert N.psat_hand(214.0) == pytest.approx(21.9, rel=0.01)
    # four half cells: what comes in with the beam leaves to the water
    for mat in ("Cu", "Nb"):
        c4 = N.cells(mat)
        assert c4["gb"] * (c4["T1"] + c4["T2"]) == pytest.approx(
            c4["q"], rel=1e-6)
    # logarithmic drawing lies below the straight line on a rising convex curve
    assert 0 < G.ni63_log(6.9, 10.9)


def test_published_gallium_runs_have_the_right_order():
    """Thisgaard et al. 2021: Ga-66 + Ga-67 0.029 to 0.15 % at the end of
    the separation; the remainder of their zinc is not known."""
    N = load(29, "l29i")
    for _, a, b, tot in N.published():
        assert tot == pytest.approx(a + b, rel=0.01)
        assert 0.029 < tot < 0.15


def test_foil_activation_by_hand():
    h = _handover()
    for iso, t_half in (("Co58", 70.86), ("Co57", 271.74)):
        y = h[f"activation.Havar.{iso}_per_proton"]["value"]
        a = h[f"activation.Havar.{iso}_after_year"]["value"]
        # atoms per year spread evenly over the year
        lam = math.log(2) / t_half
        coulomb = G.charge_year() * 3600e-6
        n = coulomb / 1.602176634e-19 * y / 365.25
        assert a == pytest.approx(
            n * (1 - math.exp(-lam * 365.25)) / 86400 / 1e6, rel=0.02)
