"""Design studio DS-II (CDR section 2): hand-checked consistency tests.

The DS-II programs only gather other chapters' results; these tests check
that the gathered numbers obey the relations the studio text teaches, by
hand, and that the gathering reads the owner chapters correctly. They never
call Report.save (outputs are written by run_all only).
"""
import pytest

from homayoun import data
from homayoun.chapters import load

budget = load(18, "ds2_budget")
cycle = load(18, "ds2_cycle")
kin = load(18, "ds2_kinetics")
pos = load(18, "ds2_positions")
conf = load(18, "ds2_confidence")


def test_hot_cycle_is_left_over_rate():
    h = budget.hot_budget()
    assert h["days"] == pytest.approx(h["left"] / h["rate"], rel=1e-12)
    # the budget rows add up to what is left for burnup
    assert sum(v for _, v in h["rows"]) == pytest.approx(h["left"], abs=1e-12)
    # hand numbers of the text: 1596 pcm / 48.4 pcm/d = 33.0 d
    # (was 1597: Chapter 11's corrected tellurium worth, -14.46 instead of
    # -13.91 pcm, makes the target row 0.6 pcm larger)
    assert 1e5 * h["left"] == pytest.approx(1596, abs=0.6)
    assert h["days"] == pytest.approx(33.0, abs=0.05)


def test_xenon_worth_is_one_and_a_half_times_its_share():
    x = budget.xenon()
    # share = (gamma/nu) r/(1 + r): 2691.0 pcm x 0.7920 = 2131 pcm (Chapter 14)
    assert 1e5 * x["share"] == pytest.approx(2691.0 * 3.8074 / 4.8074, rel=2e-4)
    # worth in the core = 1.5 x share (Chapter 14's correction of 2026-12)
    assert x["worth"] == pytest.approx(1.5 * x["share"], rel=1e-6)
    # beside CEA's published worth and the book's Monte Carlo: within 2 %
    assert x["worth"] == pytest.approx(x["cea"], rel=0.02)
    assert x["worth"] == pytest.approx(x["mc"], rel=0.02)


def test_cold_clean_is_bol_plus_xenon():
    h = budget.hot_budget()
    rho_bol = 1 - 1 / data.reg("hrr_anl.keff_leu_bol")
    # 0.031968 = worth in the core (Chapters 14 and 15); the first draft used
    # the xenon's share of the neutrons, 0.021312
    assert h["cold_clean"] == pytest.approx(rho_bol + 0.031968, abs=5e-6)


H10 = load(10, "handover").load()
PHI_TRAP = H10["anl.bol.phi_th.trap_vol_avg.axial_avg"]
PHI_FUEL = H10["anl.bol.phi_th.fuel_avg.axial_avg"]


def test_trap_thermal_conversion_and_activation_ratio():
    t = pos.trap()
    # read from Chapter 10's hand-over, not typed: f = 23 (ruling P2,
    # 2026-12-11) moved phi_th/phi2 from 0.8565 to 0.8354 and the trap
    # phi_th from 1.6289e14 to 1.5887e14
    phi2 = H10["anl.bol.phi2.trap_vol_avg.axial_avg"]
    assert t["phi_th/phi2 trap"] == pytest.approx(PHI_TRAP / phi2, rel=1e-12)
    assert t["phi_th/phi2 trap"] == pytest.approx(0.835, abs=1e-3)
    assert t["activation trap/core"] == pytest.approx(PHI_TRAP / PHI_FUEL, rel=1e-12)


def test_trap_f_is_the_register_value_not_forty():
    _, _, rows = pos.teaching_rates()
    r = {x[0]: x for x in rows}
    f_reg = data.reg("spectra06.f_ratio")[0]
    assert r["flux trap"][2] == pytest.approx(f_reg)
    assert f_reg == pytest.approx(23.0)
    # hand, the studio's display: (0.130 + 6.70/35) / (0.130 + 6.70/23)
    hand = (0.130 + 6.70 / 35) / (0.130 + 6.70 / 23)
    assert pos.centre_effect(rows)["mo"] == pytest.approx(hand, rel=3e-3)


def test_teaching_rates_use_owner_fluxes_and_chapter_6_method():
    _, g, rows = pos.teaching_rates()
    r = {x[0]: x for x in rows}
    assert g == pytest.approx(1.828, abs=1e-3)
    # unrounded owner values (Ch 10 hand-over), not 1.6e14 / 3.1e13
    assert r["flux trap"][1] == pytest.approx(PHI_TRAP, rel=1e-12)
    assert r["in-core"][1] == pytest.approx(PHI_FUEL, rel=1e-12)
    assert r["in-core"][2] == pytest.approx(5.41, abs=1e-3)
    # hand: 1.828 x 2020 b x 3.1424e13 + 1087 b x 3.1424e13 / 5.41
    hand = (1.828 * 2020 * 3.1424e13 + 1087 * 3.1424e13 / 5.41) * 1e-24
    assert r["in-core"][4] == pytest.approx(hand, rel=1e-3)
    # reflector and pneumatic keep the Ch 6 teaching values (WE 6-3 method)
    assert r["pneumatic"][1] == pytest.approx(1.0e13)
    # epithermal share of Mo-98 in-core is still 0.905
    assert r["in-core"][7] == pytest.approx(0.905, abs=1e-3)


def test_xenon_cancels_in_the_hot_budget():
    h, x = budget.hot_budget(), budget.xenon()
    hot_loss = sum(v for _, v in h["rows"][1:]) + h["xe"]
    # cold clean = rho_BOL + |rho_X|, then - |rho_X|: left does not depend on it
    assert h["left"] == pytest.approx(h["rho_bol"] + hot_loss, abs=1e-12)
    for xe in (x["worth"], x["cea"], x["eir"]):
        assert (h["rho_bol"] + xe - xe + hot_loss) / h["rate"] == pytest.approx(
            h["days"], rel=1e-12)


def test_cycle_year_scales_with_energy():
    d = cycle.solve()
    b, h = d["bench"], d["hot"]
    # the 5 % step year reproduces Chapter 14's WE 14-5
    assert b["eq"] == pytest.approx(d["ref"]["eq"], rel=1e-9)
    assert b["mwd"] == pytest.approx(3110, abs=1)
    # fuel per year is proportional to energy per year (same discharge burnup)
    assert h["eq"] / b["eq"] == pytest.approx(h["mwd"] / b["mwd"], rel=1e-12)
    # hand: 365.25 / (33.02 + 7) cycles, each 33.02 full-power days
    assert h["per_year"] == pytest.approx(365.25 / (d["fpd_hot"] + 7.0), rel=1e-12)


def test_small_reactivity_period_estimate():
    k = kin.kinetics()
    beta = data.reg("hrr.beta_eff")
    assert k["lam_bar"] == pytest.approx(beta / k["sum_bl"], rel=1e-9)
    # eq-ch12-period-small: T = ell_eff / rho; Chapter 12 prints 126.3 s and 1263 s
    assert k["T01_small"] == pytest.approx(126.3, abs=0.05)
    assert k["T001_small"] == pytest.approx(1263, abs=0.5)
    # good at 0.01 $ (3 %), poor at 0.1 $ (34 %)
    assert k["T001_small"] / k["T001"] - 1 == pytest.approx(0.03, abs=0.005)
    assert k["T01_small"] / k["T_01"] - 1 == pytest.approx(0.34, abs=0.005)


def test_final_state_power_change_of_the_te_target():
    d = kin.solve()
    # 14.46 pcm / 13.38 pcm/MW = 1.08 MW (Chapter 13's l_target; was 13.91
    # and 1.04 before Chapter 11 corrected the tellurium worth)
    assert d["dp_te"] == pytest.approx(14.46 / 13.38, rel=2e-3)


def test_ledger_differences_and_k_rows():
    rows = {r[0]: r for r in conf.solve()["rows"]}
    for key, r in rows.items():
        assert r[6] == pytest.approx(r[2] / r[4] - 1.0, rel=1e-12)
    k = rows["k_fresh"]
    assert 1e5 * (1 / k[4] - 1 / k[2]) == pytest.approx(888, abs=1)


def test_seven_laboratories_days_and_fuel():
    lab = {x["lab"]: x for x in cycle.labs()}
    # hand: (1749 - 486)/48.4 = 26.1 d, (5464 - 486)/48.4 = 102.9 d
    assert lab["EIR"]["days"] == pytest.approx((1749 - 486) / 48.4, abs=0.1)
    assert lab["JAERI"]["days"] == pytest.approx((5464 - 486) / 48.4, abs=0.2)
    d = [x["days"] for x in lab.values()]
    g = [x["g"] for x in lab.values()]
    assert max(d) / min(d) == pytest.approx(3.94, abs=0.02)
    assert max(g) / min(g) == pytest.approx(1.187, abs=0.002)
    # fuel follows the share of time at power only: g = 365.25 x t/(t+7) x 10 x g_bal
    for x in lab.values():
        hand = 365.25 * x["days"] / (x["days"] + 7.0) * 10.0 * cycle.solve()["g_bal"]
        assert x["g"] == pytest.approx(hand, rel=1e-9)


def test_xenon_after_the_stop_blocks_the_core_by_hand():
    d = budget.solve()
    b, e = budget.added("BOL"), budget.added("EOL")
    # hand, between the rows 18 h (2097) and 20 h (1673): 18 + 2 x 14/424
    assert budget.crossing(b, 1e5 * d["rho"][1], True) == pytest.approx(
        18 + 2 * (2097 - 2083) / (2097 - 1673), abs=0.02)
    # 28 h (194) and 30 h (-167): 28 + 2 x 52/361
    assert budget.crossing(e, 1e5 * d["rho"][2], True) == pytest.approx(
        28 + 2 * (194 - 142) / (194 + 167), abs=0.02)


def test_numbers_of_the_studio_text_are_the_programs_numbers():
    """The studio quotes these numbers in prose: each must still be what the
    owner chapters give, or this test names the sentence that went stale."""
    import io
    import os
    import re

    from homayoun.report import ROOT
    d, cy, k = budget.solve(), cycle.solve(), kin.solve()
    h, x, c = d["hot"], d["xe"], d["ctl"]
    r = {q[0]: q for q in pos.solve()["rates"]}
    lab = cycle.labs()
    u = conf.uncertainty()
    rows_c = {q[0]: q for q in conf.solve()["rows"]}
    says = {
        "$5280$": f"${1e5 * h['cold_clean']:.0f}$",
        "$1596$": f"${1e5 * h['left']:.0f}$",
        "$33.0$": f"${h['days']:.1f}$",
        "$2.74$": f"${c['ratio']:.2f}$",
        "$14470$": f"${-1e5 * c['rods']:.0f}$",
        "$9190$": f"${-1e5 * c['sd_water']:.0f}$",
        "$8975$": f"${-1e5 * c['sd_al']:.0f}$",
        "$3197$": f"${1e5 * x['worth']:.0f}$",
        "$5.06$": f"${pos.trap()['activation trap/core']:.2f}$",
        "$4.86$": f"${r['flux trap'][4] / r['in-core'][4]:.2f}$",
        "$1.56$": f"${r['flux trap'][6] / r['in-core'][6]:.2f}$",
        "$0.8354$": f"${pos.trap()['phi_th/phi2 trap']:.4f}$",
        "$1.42$": f"${H10['anl.bol.phi2.fuel_avg.axial_avg'] / PHI_FUEL:.2f}$",
        "$5.94$": f"${r['flux trap'][4] * 1e7:.2f}$",
        "$6.69$": f"${r['flux trap'][6] * 1e11:.2f}$",
        "$0.763$": f"${pos.centre_effect(pos.teaching_rates()[2])['mo']:.3f}$",
        "$6.9$": f"${pos.foil_ratio()['lo'] * pos.foil_ratio()['factor']:.1f}$",
        "$7.5$": f"${pos.foil_ratio()['hi'] * pos.foil_ratio()['factor']:.1f}$",
        "$185$": f"${round(rows_c['beta'][6], 3) * 1e5 * h['cold_clean']:.0f}$",
        "$1.08$": f"${k['dp_te']:.2f}$",
        "$600$": f"${k['T_te']:.0f}$",
        "$9.13$": f"${cy['hot']['per_year']:.2f}$",
        "$3507$": f"${cy['hot']['g']:.0f}$",
        "$18.0$": f"${cy['hot']['eq']:.1f}$",
        "$18.8$": f"${cy['hot']['phys']:.1f}$",
        "$26$": f"${min(q['days'] for q in lab):.0f}$",
        "$103$": f"${max(q['days'] for q in lab):.0f}$",
        "$29$": f"${min(q['own'] for q in lab):.0f}$",
        "$133$": f"${max(q['own'] for q in lab):.0f}$",
        "$242$": f"${u['need']:.0f}$",
        "$5027$": f"${c['mc_rho']:.0f}$",
        "$526\\pm44$": f"${c['trap_pcm']:.0f}\\pm{c['trap_se']:.0f}$",
    }
    path = os.path.join(ROOT, "chapters", "18", "_18-zz-ds2.qmd")
    text = io.open(path, encoding="utf-8").read()
    for printed, now in says.items():
        assert printed == now, f"studio text says {printed}, programs say {now}"
        # the number may stand alone or inside a display equation
        core = printed.strip("$")
        found = re.search(r"(?<![\d.])" + re.escape(core) + r"(?![\d]|\.\d)", text)
        assert found, f"{printed} no longer in the studio text"
