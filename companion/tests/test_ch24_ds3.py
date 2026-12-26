"""Design studio DS-III (CDR section 3): hand-checked consistency tests.

The DS-III programs only gather other chapters' results (read by name);
these tests check that the gathered numbers obey the relations the studio
text teaches, by hand, and that the gathering reads the owners correctly.
They never call Report.save (outputs are written by run_all only).
"""
import math

import pytest

from homayoun.chapters import load

flow = load(24, "ds3_flow")
decay = load(24, "ds3_decay")
mat = load(24, "ds3_materials")
led = load(24, "ds3_ledger")
cdr = load(24, "ds3_cdr")


def test_plate_power_closes_to_plate_share():
    d = flow.solve()
    assert d["p_plate"] == pytest.approx(0.955 * 10e6, rel=2e-4)
    # hand: 229 260.9 W/m2 x 41.6556 m2
    assert d["p_plate"] == pytest.approx(229260.9 * 41.6556, rel=1e-6)


def test_energy_balance_three_bases():
    d = flow.solve()
    rr = d["rises"]
    # loop 1000 m3/h at 38 C: 8.675 K; elements carry 97.7 % of the network
    assert rr["loop"] == pytest.approx(8.675, abs=5e-4)
    assert rr["elements"] > rr["loop"]
    # mass flow, not volume at another temperature: 0.9771 x 275.83 kg/s
    assert d["w_el"] == pytest.approx(0.9771194 * 275.83, rel=1e-4)
    # Ch 19's 551 inner-channel flows are 7.8 % below the element flow
    assert d["w19"] / d["w_el"] == pytest.approx(0.9223, abs=1e-4)
    assert rr["ch19"] / rr["elements"] - 1 == pytest.approx(0.0843, abs=5e-4)
    # where the rest goes: the four control elements (absorber slots) take
    # about four fifths, the outer channels of the standard elements the rest
    ex = d["exc"]
    assert ex["total"] == pytest.approx(d["w_el"] - d["w19"], rel=1e-6)
    assert ex["share"] == pytest.approx(0.84, abs=0.005)
    # rise x flow x cp returns the power
    assert rr["elements"] * d["w_el"] * d["cp"] == pytest.approx(10e6)


def test_velocity_bases_are_not_symmetric():
    v = flow.solve()["v"]
    below = v["inner"] / v["equal"] - 1
    above = v["equal"] / v["inner"] - 1
    assert below == pytest.approx(-0.0987, abs=5e-4)
    assert above == pytest.approx(0.1095, abs=5e-4)
    # 1 + above = 1/(1 + below)
    assert 1 + above == pytest.approx(1 / (1 + below))


def test_film_coefficient_follows_velocity_to_the_0_8():
    d = flow.solve()
    h21, v = d["h21"], d["v"]
    n = math.log(h21["h_mean_v551_W_m2K"] / h21["h_mean_ch20_W_m2K"]) \
        / math.log(v["equal"] / v["inner"])
    assert n == pytest.approx(0.8, abs=1e-3)       # Dittus-Boelter


def test_spec_factor_is_exactly_the_engineering_factor():
    d = flow.solve()
    q19 = d["plates"]["spec hot plate"]["q0_W_m2"]
    assert d["h21"]["q_peak_W_m2"] / q19 == pytest.approx(1.2, abs=2e-4)
    assert d["factor_hot"] == pytest.approx(1.68, abs=3e-3)   # 1.4 x 1.2


def test_percentage_bases_reverse():
    below, above = decay.bases(1 / 0.838)
    assert below == pytest.approx(-16.2, abs=0.05)
    assert above == pytest.approx(19.3, abs=0.05)
    # (1 + below/100)(1 + above/100) = 1
    assert (1 + below / 100) * (1 + above / 100) == pytest.approx(1.0)


def test_decay_power_hand_check_and_ranges():
    d = decay.solve()
    assert d["src"]["1 h"][1] == pytest.approx(0.01110 * 1e4, rel=1e-3)
    # D-915: Way-Wigner below the summation, summation base, 10 s - 1 h
    lows = [decay.bases(d["ww23"][t][1] / d["ww23"][t][0])[0]
            for t in (10, 60, 600, 3600)]
    assert min(lows) == pytest.approx(-25.7, abs=0.1) or min(lows) < -25
    gam = [decay.bases(d["ww23"][t][6])[0] for t in (10, 60, 600, 3600)]
    assert gam[0] == pytest.approx(-21.9, abs=0.1)
    assert min(gam) == pytest.approx(-34.9, abs=0.1)


def test_natural_circulation_rise_is_p_over_w_cp():
    d = decay.solve()
    p, w, _, rise = d["nc"]["1 h"][:4]
    assert rise == pytest.approx(p * 1e3 / (w * 4179.0), rel=2e-3)


def test_oxide_range_moves_with_wall_temperature_not_with_the_ratio():
    d = mat.solve()
    b, o = d["ox"]["bench"], d["ox"]["ours"]
    # Chapter 24's published range is reproduced for the benchmark factors
    assert b["one"]["griess"] == pytest.approx(11.87, abs=0.01)
    assert b["life"]["griess"] == pytest.approx(82.86, abs=0.02)
    # our core, by hand: 30480 um x 9631^0.778 x exp(-4600/364.96)
    hand = 30480 * 9631 ** 0.778 * math.exp(-4600 / 364.956)
    assert o["life"]["griess"] == pytest.approx(hand, rel=2e-3)
    # the hotter wall moves Griess by exp(b (1/T1 - 1/T2)); the range stays
    # about a hundredfold
    for x in (b, o):
        for t in ("one", "life"):
            assert 100 < x[t]["griess"] / x[t]["pawel"] < 140
    assert o["life"]["drop"] == pytest.approx(
        757.5e3 * o["life"]["griess"] * 1e-6 / 2.25, rel=1e-3)


def test_two_channels_reproduce_chapter_21():
    d = flow.solve()
    h21, b, o = d["h21"], d["two"]["bench"], d["two"]["ours"]
    assert b["Tw"] == pytest.approx(h21["Tw_max_C"], abs=1e-6)
    assert o["Tw"] == pytest.approx(h21["Tw_max_water_trap_C"], abs=1e-6)
    for x in (b, o):
        assert x["Tb"] + x["q"] / x["h"] == pytest.approx(x["Tw"])
        assert x["ofi_hand"] == pytest.approx(x["ofi"], abs=1e-3)
        assert x["onb_hand"] < x["onb"]          # the hand estimate is low
        # onset of boiling is first in every definition; the order of the
        # other two is not fixed: S-K below OFI as a flux ratio, above it as
        # the power that brings the outlet to saturation
        assert x["onb"] < min(x["ofi"], x["sk"], x["mirshak"], x["r_sat"])
        assert x["sk"] < x["ofi"] < x["r_sat"]


def test_wall_difference_splits_into_radial_and_axial():
    """The two hot channels differ in their factors, not in the core: our
    radial-local factors add, our flatter axial shape takes away."""
    t = flow.solve()["two"]
    s = t["split"]
    assert s["mid"] == pytest.approx(75.57, abs=0.01)
    assert s["radial"] > 0 > s["axial"]
    assert s["radial"] + s["axial"] == pytest.approx(
        t["ours"]["Tw"] - t["bench"]["Tw"])


def test_hand_wall_in_natural_circulation():
    d = decay.solve()
    w = decay.nc_wall(d["src"]["1 h"][1] * 1e3)
    # Chapter 22's own printed estimate is reproduced (67.3 C) ...
    assert w["bench"] == pytest.approx(d["nc"]["1 h"][5], abs=0.06)
    # ... and our core by hand: 38 + 2.28 x 14.17 + 3.304 x 2.17
    assert w["ours"] == pytest.approx(38 + 2.28 * 14.17 + 3.304 * 2.17,
                                      abs=0.05)


def test_capsule_with_the_wall_in_contact():
    """Only the water gone: later than the bare target, earlier than the
    lumped estimate, and not a matter of the grid or the step."""
    k, c = decay.coupled(), decay.solve()["cap"]
    assert c["t_loss"] < k["t"] < k["hand"]
    assert k["rate"] == pytest.approx(87.85 / 13.64, rel=1e-3)
    assert decay.coupled(80, 0.05)["t"] == pytest.approx(k["t"], abs=0.05)
    assert decay.coupled(40, 0.025)["t"] == pytest.approx(k["t"], abs=0.05)
    assert k["wall"] > 660            # above the melting point of aluminium


def test_same_water_shrinks_the_oxide_range():
    d = mat.solve()
    for x in ("bench", "ours"):
        life = d["ox"][x]["life"]
        assert life["griess5"] / life["griess"] == pytest.approx(443 / 1200)
    lo = d["local"]
    assert lo["ours"]["drop"] == pytest.approx(
        742.9e3 * 128.6e-6 / 2.25, rel=2e-3)
    # oxide net of the metal, both walls, % of the 2230 um gap
    assert lo["ours"]["net"] == pytest.approx(
        100 * 2 * 128.6 * (1 - 1 / 1.4) / 2230, abs=0.01)
    assert lo["bench"]["net"] == pytest.approx(
        d["gap"]["hot-spot bound", "oxide net of metal"], abs=0.01)


def test_way_wigner_constant_of_the_data_table():
    inp = load(24, "ds3_inputs")
    d = decay.solve()
    t, big = 3600.0, 3600.0 + d["cycle_d"] * 86400.0
    assert d["cycle_d"] == pytest.approx(40.14, abs=0.005)
    assert inp.WW_C * (t ** -0.2 - big ** -0.2) == pytest.approx(
        0.00903, abs=5e-6)


def test_capsule_without_cooling_is_counted_from_the_mean():
    c = decay.solve()["cap"]
    hand = (c["melt"] - c["mean"]) / c["rate"]
    assert hand == pytest.approx(c["t_loss"], abs=0.1)
    assert (c["melt"] - c["centre"]) / c["rate"] < c["t_loss"] - 6


def test_fission_density_bases():
    d = mat.solve()
    assert d["f24"] / d["f19"] - 1 == pytest.approx(0.0504, abs=2e-4)
    assert d["f19"] / d["f24"] - 1 == pytest.approx(-0.0480, abs=2e-4)


def test_ledger_has_a_base_for_every_difference():
    for x in led.rows():
        if x["d"] is not None:
            assert x["base"], x["q"]
        assert x["kind"] in led.KIND
        assert x["cure"] in ("write", "calculate", "measure") \
            or x["kind"] == "none"


def test_cdr_rows_are_labelled():
    rs = cdr.rows()
    assert len(rs) >= 20
    for s, q, v, tag, sure in rs:
        assert s in cdr.SEC and tag and sure


def test_numbers_of_the_studio_text_are_the_programs_numbers():
    """The studio quotes these numbers in prose: each must still be what the
    owner chapters give, or this test names the sentence that went stale."""
    import io
    import os
    import re

    from homayoun.report import ROOT
    fl, dc, ma = flow.solve(), decay.solve(), mat.solve()
    b, o, rr = fl["two"]["bench"], fl["two"]["ours"], fl["rises"]
    ob, oo, cap, be = ma["ox"]["bench"], ma["ox"]["ours"], dc["cap"], ma["be"]
    nc, src, lof = dc["nc"], dc["src"], dc["lof"]
    kinds = [x["kind"] for x in led.rows()]
    p = "first fuel maximum (before the scram bites)"
    sp, fac, loc, k = (fl["two"]["split"], fl["two"]["factors"], ma["local"],
                       decay.coupled())
    ncw = decay.nc_wall(src["1 h"][1] * 1e3)
    cures = [x["cure"] for x in led.rows()]
    ww1h = dc["ww"]["1 h"]
    says = {
        "8.68": f"{rr['loop']:.2f}", "8.88": f"{rr['elements']:.2f}",
        "9.63": f"{rr['ch19']:.2f}", "3.064": f"{fl['v']['inner']:.3f}",
        "3.400": f"{fl['v']['equal']:.3f}",
        "275.8": f"{fl['w_nom']:.1f}", "269.5": f"{fl['w_el']:.1f}",
        "248.6": f"{fl['w19']:.1f}", "0.9771": f"{fl['share_el']:.4f}",
        "20.9": f"{fl['exc']['total']:.1f}",
        "16.2": f"{sp['radial']:.1f}", "3.9": f"{-sp['axial']:.1f}",
        "75.6": f"{sp['mid']:.1f}", "2.10": f"{fac['F_film']:.2f}",
        "1.9": f"{fac['F_rise']:.1f}", "1.311": f"{fac['F_z']:.3f}",
        "2.28": f"{ncw['fw']:.2f}", "3.30": f"{ncw['ff']:.2f}",
        "14.17": f"{ncw['rise']:.2f}", "2.17": f"{ncw['film']:.2f}",
        "77.5": f"{ncw['ours']:.1f}",
        "1.66": f"{flow.SK_LOW * o['sk']:.2f}",
        "318.9": f"{dc['total']['1 min']:.1f}",
        "114.2": f"{dc['total']['1 h']:.1f}",
        "34.0": f"{dc['total']['1 d']:.1f}",
        "85.9": f"{lof['core flow passes zero']:.1f}",
        "53.81": f"{o['Tw'] - 38:.2f}", "21.9": f"{o['rise']:.1f}",
        "1.33": f"{1 + o['gap'] / o['Tw']:.2f}",
        "93": f"{o['Tb'] + o['q'] / b['h']:.0f}",
        "98": f"{k['t']:.0f}", "6.44": f"{k['rate']:.2f}",
        "63": f"{cap['t_hot']:.0f}",
        "11250": f"{10 * round(ma['g']['a_mil'][0] * 2.54):d}",
        "47.5": f"{oo['life']['griess5']:.1f}",
        "51": f"{oo['life']['griess5'] / oo['life']['pawel']:.0f}",
        "6.8": f"{oo['one']['griess5']:.1f}",
        "3.0": f"{ma['kim']['ours', 5.0][0]:.1f}",
        "5.1": f"{ma['kim']['bench', 5.5][1]:.1f}",
        "92": f"{ma['kim']['bench', 6.5][1]:.0f}",
        "3.5": f"{100 * loc['ours']['slope']:.1f}",
        "42.5": f"{loc['ours']['drop']:.1f}",
        "134": f"{loc['ours']['metal']:.0f}",
        "3.3": f"{loc['ours']['net']:.1f}", "5.9": f"{loc['ours']['high']:.1f}",
        "75": f"{ma['years_hfbr']['flux trap']:.0f}",
        "23": f"{ma['si']['flux trap'][2]:.0f}",
        "17011": f"{fl['h21']['h_mean_ch20_W_m2K']:.0f}",
        "18485": f"{fl['h21']['h_mean_v551_W_m2K']:.0f}",
        "91.8": f"{o['Tw']:.1f}", "79.5": f"{b['Tw']:.1f}",
        "40.57": f"{o['film']:.2f}", "31.91": f"{b['film']:.2f}",
        "27.53": f"{fl['loc19']['film']:.2f}",
        "73.8": f"{fl['plates']['spec hot plate']['T_wall_max_C']:.1f}",
        "83.4": f"{o['Tw_no_eng']:.1f}", "89.0": f"{b['mixed_Tw']:.1f}",
        "104": f"{o['mixed_Tw']:.0f}", "12.3": f"{o['Tw'] - b['Tw']:.1f}",
        "3.6": f"{o['Tb'] - b['Tb']:.1f}",
        "8.7": f"{o['film'] - b['film']:.1f}",
        "52.9": f"{38 + fl['hot']['element']:.1f}",
        "54.2": f"{38 + fl['hot']['inner']:.1f}",
        "2.70": f"{o['ofi']:.2f}", "3.66": f"{b['ofi']:.2f}",
        "1.57": f"{o['onb_hand']:.2f}", "2.01": f"{b['onb_hand']:.2f}",
        "1.70": f"{o['onb']:.2f}", "2.25": f"{b['onb']:.2f}",
        "17.0": f"{10 * o['onb']:.1f}", "22.5": f"{10 * b['onb']:.1f}",
        "27.0": f"{10 * o['ofi']:.1f}", "36.6": f"{10 * b['ofi']:.1f}",
        "2.48": f"{o['sk']:.2f}", "3.25": f"{b['sk']:.2f}",
        "3.39": f"{o['r_sat']:.2f}", "4.60": f"{b['r_sat']:.2f}",
        "5.22": f"{o['mirshak']:.2f}", "7.08": f"{b['mirshak']:.2f}",
        "313.3": f"{src['1 min'][1]:.1f}", "111.0": f"{src['1 h'][1]:.1f}",
        "32.1": f"{src['1 d'][1]:.1f}", "23.4": f"{nc['1 min'][3]:.1f}",
        "14.2": f"{nc['1 h'][3]:.1f}", "7.7": f"{nc['1 d'][3]:.1f}",
        "92.7": f"{nc['1 min'][5]:.1f}", "67.3": f"{nc['1 h'][5]:.1f}",
        "52.6": f"{nc['1 d'][5]:.1f}", "0.495": f"{dc['pool1h'][1]:.3f}",
        "18.6": f"{-decay.bases(1 / ww1h)[0]:.1f}",
        "22.9": f"{decay.bases(1 / ww1h)[1]:.1f}",
        "61.19": f"{lof[p]:.2f}",
        "62.79": f"{lof['second fuel maximum']:.2f}",
        "89.7": f"{lof['t_second']:.1f}",
        "87.85": f"{cap['P']:.2f}", "78.8": f"{cap['t_loss']:.1f}",
        "72.2": f"{cap['t_centre']:.1f}", "163.8": f"{cap['centre']:.1f}",
        "278.8": f"{cap['ar']:.1f}",
        "528": f"{mat.read_cols(23, 'l_loss', '0.0 yes')[2]:.0f}",
        "128.6": f"{oo['life']['griess']:.1f}",
        "82.9": f"{ob['life']['griess']:.1f}",
        "18.4": f"{oo['one']['griess']:.1f}",
        "11.9": f"{ob['one']['griess']:.1f}",
        "0.147": f"{oo['one']['pawel']:.3f}",
        "0.115": f"{ob['one']['pawel']:.3f}",
        "0.93": f"{oo['life']['pawel']:.2f}",
        "0.73": f"{ob['life']['pawel']:.2f}",
        "126": f"{oo['one']['griess'] / oo['one']['pawel']:.0f}",
        "103": f"{ob['one']['griess'] / ob['one']['pawel']:.0f}",
        "138": f"{oo['life']['griess'] / oo['life']['pawel']:.0f}",
        "114": f"{ob['life']['griess'] / ob['life']['pawel']:.0f}",
        "1.55": f"{oo['life']['griess'] / ob['life']['griess']:.2f}",
        "43": f"{oo['life']['drop']:.0f}",
        "21.3": f"{ob['life']['drop']:.1f}", "3.7": f"{100 * ma['slope']:.1f}",
        "2.1": f"{ma['gap']['hot-spot bound', 'oxide net of metal']:.1f}",
        "2.63": f"{ma['gap']['hot-spot bound', 'meat swelling']:.2f}",
        "4.8": f"{ma['gap']['hot-spot bound', 'total']:.1f}",
        "4.5": f"{100 * 0.1 / 2.23:.1f}",
        "7.3": f"{100 * (1 - fl['flow_q']):.1f}",
        "8.16": f"{mat.read_kv(24, 'l_griess', '  Pawel extrapolated in velocity by'):.2f}",
        "2.375": f"{ma['si_level']:.3f}", "30.6": f"{be['life']:.1f}",
        "38.3": f"{be['one_swap']:.1f}", "606": f"{-be['out'][96][4]:.0f}",
        "1674": f"{-be['out'][384][4]:.0f}",
        "25.63": f"{fl['dp']['core']:.2f}",
    }
    path = os.path.join(ROOT, "chapters", "24", "_24-zz-ds3.qmd")
    text = io.open(path, encoding="utf-8").read()
    for printed, now in says.items():
        assert printed == now, f"studio text says {printed}, programs {now}"
        found = re.search(r"(?<![\d.])" + re.escape(printed)
                          + r"(?![\d]|\.\d)", text)
        assert found, f"{printed} no longer in the studio text"
    # words that stand for a number
    assert 10e6 / src["1 min"][1] / 1e3 == pytest.approx(32, abs=0.5)
    assert fl["w_el"] / nc["1 min"][0 + 1] == pytest.approx(84, abs=1)
    assert be["out"][96][0] / be["he0"] == pytest.approx(4.0, abs=0.06)
    assert ma["far"]["flux"] == pytest.approx(4.16, abs=0.01)
    assert ma["res"] / mat.GRIESS_LONGEST_H == pytest.approx(13, abs=0.1)
    assert (cap["u"] / (cap["centre"] - cap["t_bulk"])) == pytest.approx(
        1 / 3, abs=0.02)
    # the sentences that count the rows of the table of disagreements
    assert len(kinds) == 19
    assert (kinds.count("basis"), kinds.count("definition"),
            kinds.count("core")) == (5, 3, 1)
    assert kinds.count("relation") + kinds.count("model") == 9
    # of those nine: one is a matter of writing, five of calculating better,
    # three of measuring; the first nine are all a matter of writing
    late = [c for c, x in zip(cures, kinds) if x in ("relation", "model")]
    assert (late.count("write"), late.count("calculate"),
            late.count("measure")) == (1, 5, 3)
    assert cures.count("write") == 10
