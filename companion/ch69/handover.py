r"""Chapter 69 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic (tag m);
each note is generated from the variables that compute the value and names each input's tag.  The
inputs (register group econ69, A-1360 ... A-1375, tag c, one entry tag b) are not published here.
Rate bases are named by the chapter that owns the rate (ch68 0.05, ch43 0.07, ch5 0.08), never by the
number.  Nothing is a price, a contract term, a limit, a design value or an adequacy claim.
Raw strings only."""
import json
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch69", "expected", "handover.json")
SRC = "Chapter 69 teaching models (register group econ69, A-1360 ... A-1376, tags c and b)"
RET = c.RET
R = {"ch68": c.RT["low"], "ch43": c.RT["mid"], "ch5": c.RT["high"]}


def build():
    VJ = json.load(open(os.path.join(ROOT, "companion", "ch69", "expected", "valid.json"), encoding="utf-8"))
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": RET}

    nmc = int(c.UNC["mc_n"])
    nb = int(c.UNC["batches"])
    i3 = c.CLS["class_no"].index(3)
    put("cost.base_estimate_Mcu", VJ["cbs_base"], "Mcu",
        f"direct {sum(v for _, v in c.CBS['lines']):.1f} Mcu x (1 + {c.CBS['epcm_fraction']}) x (1 + {c.CBS['owner_fraction']}); lines, EPCM and owner fractions A-1360 (c); direct sum is Chapter 5's option B capex (A-085)")
    put("cost.escalated_Mcu", VJ["cbs_base"] * VJ["cbs_esc"], "Mcu",
        f"base estimate x escalation factor {VJ['cbs_esc']:.5f}: spend profile {c.CBS['spend_profile']}, {c.CBS['escalation_per_a']} per a, mid-year (A-1360, c)")
    put("cost.class3.p80_contingency_Mcu", VJ["we4_contingency"], "Mcu",
        f"class 3 band {c.CLS['low'][i3]:+.2f}/{c.CLS['high'][i3]:+.2f} READ BY NAME from Chapter 41's ch41.estimate_class (A-813, b, a secondary summary of AACE RP 18R-97; its open item U-403, so the band itself needs confirmation), read as the {c.CLS['confidence']:.0%} two-sided interval of a lognormal, which is THIS chapter's choice (A-1361, c; Chapter 41 reads the same band at {c.CONF41:.0%}); contingency = P80 budget minus the base estimate; closed form")
    put("cost.class3.p_actual_exceeds_estimate", VJ["we4_p_over"], "fraction",
        f"Phi(A/2sigma) with A = ln[(1+l)(1+h)] for the class 3 band {c.CLS['low'][i3]:+.2f}/{c.CLS['high'][i3]:+.2f} read by name from Chapter 41 (A-813, b, U-403) at this chapter's {c.CLS['confidence']:.0%} interval (A-1361, c); the estimate lies below the median because the band is not log-symmetric, so this exceeds one half")
    put("cost.scale.fitted_exponent", VJ["scale_n"], "-",
        f"least-squares slope of ln cost on ln size over {len(c.SCL['vendor_sizes_GBq_per_batch'])} invented quotes (A-1362, c); the generator exponent is {c.SCL['truth_exponent']}, noise sd {c.SCL['noise_log_sd']}")
    put("cost.scale.fitted_exponent_se", VJ["scale_se_n"], "-", "standard error of that slope from the residual variance of the six points (A-1362, c)")
    put("cost.contingency.p80_Mcu", VJ["contin_p80"], "Mcu",
        f"P80 of base estimate plus line uncertainty (rho {c.UNC['rho_base']}) plus risk register, minus the base; n {nmc} histories, batch se {VJ['contin_p80_se']:.4f} Mcu from {nb} batches (A-1363 c, A-1364 c)")
    put("cost.contingency.flat_rule_confidence", VJ["contin_flat_conf"], "fraction",
        f"probability that base + {c.RSK['flat_rule']:.0%} of base covers the cost, same n {nmc} histories, se {0.5 / nmc ** 0.5:.4f} (A-1364, c)")
    put("cost.sum.independent_p80_below_sum_of_p80_fraction", (VJ["sum_p80_lines"] - VJ["sum_rho0_p80"]) / VJ["sum_p80_lines"], "fraction",
        f"six lines at rho 0: P80 of the sum is below the sum of the six P80 by this share of the latter; n {nmc}; at rho 1 the two coincide to within the sampling se {VJ['sum_rho1_se']:.4f} Mcu (A-1363, c)")
    for nm, rt in R.items():
        # the Chapter 68 clause is TRUE OF ONE KEY ONLY, so it is attached to that key and not to
        # its two siblings: a note must describe the value a consumer just resolved (D-929(b)).
        same_as_68 = ("; at THIS rate the factor is the same number Chapter 68 used for its fund, "
                      "which now publishes no pv factor of its own and carries it in the basis of "
                      "its payment key instead" if nm == "ch68" else
                      "; Chapter 68's fund is at 0.05, NOT this rate, so no Chapter 68 comparison "
                      "applies to this key")
        put(f"money.pv_factor_40a.at_rate_{nm}", m.pv(1.0, rt, 40), "-",
            f"(1 + r)^-40 at r = {rt}, the rate Chapter {nm[2:]} uses; the book holds three rates and names "
            f"each by its owner chapter (A-1365, c); this chapter OWNS the discounting machinery{same_as_68}")
    put("money.cost_per_dose.B.at_rate_ch68", VJ["lcoe_flat_005"], "cu/dose", "option B: Chapter 5 capex, fixed, variable, life and demand (A-085 c) at the rate of Chapter 68")
    put("money.cost_per_dose.B.at_rate_ch43", VJ["lcoe_flat_007"], "cu/dose", "same inputs at the rate of Chapter 43")
    put("money.cost_per_dose.B.at_rate_ch5", VJ["lcoe_flat_008"], "cu/dose", "same inputs at Chapter 5's own rate; reproduces its printed 886")
    put("money.cost_per_dose.B_with_build_and_ramp.at_rate_ch5", VJ["lcoe_ramp_008"], "cu/dose",
        f"ratio of PVs with build profile {c.CAM['build_profile']} and ramp {c.CAM['ramp']} (A-1366 c) at Chapter 5's rate")
    put("money.cost_per_delivered_GBq.B.at_rate_ch5", VJ["gbq_cost_per_gbq"], "cu/GBq",
        f"cost per dose divided by {c.CAM['dose_MBq_at_injection'] / 1000:.3f} GBq at injection (Chapter 43 value, c)")
    put("money.delivered_over_eob_fraction", VJ["gbq_delivered_over_eob"], "-",
        f"decay-corrected yield {c.CAM['decay_corrected_yield']} x decay over {c.CAM['synthesis_min']:g} min of synthesis and {c.CAM['transport_h']:g} h of transport; F-18 half-life from nuclear data (a)")
    put("money.breakeven_doses_A_vs_B.at_rate_ch68", VJ["we1_be_005"], "doses/a", "doses per a above which option B costs less per dose than option A, Chapter 5 inputs (c)")
    put("money.breakeven_doses_A_vs_B.at_rate_ch5", VJ["we1_be_008"], "doses/a", "same at Chapter 5's rate; reproduces its printed 10154")
    put("money.availability_cost_one_crew_per_dose", VJ["util_cost_A1"] - VJ["util_cost_perfect"], "cu/dose",
        "extra cost per dose because the facility is up with the Chapter 66 one-crew availability and the rest is bought at option A's price (Chapter 66 availability key, m; Chapter 5 inputs, c)")
    put("money.tornado.demand_swing_cu", VJ["tor_demand_swing"], "cu/dose", f"swing of the cost per dose over the demand range {c.TOR['demand']} about the base (A-1367, c); largest of seven")
    put("sched.mean_length_days.lognormal", VJ["sched_mean_lognormal"], "d",
        f"{int(c.SCH['mc_n']) * 2} histories of Chapter 62's 18 tasks, lognormal log-sd {c.M62C.CH['dur_logsd']} about the planned durations (Chapter 62 inputs c); Chapter 62's own 20000-history mean is {c.V62['chain_mc_mean']:.3f} d")
    put("sched.probability_of_plan_date.lognormal", VJ["sched_p_plan_lognormal"], "fraction", f"P(project length <= {c.DLY['due_day']:g} d), same histories (A-1371, c)")
    put("sched.merge_bias_days.lognormal", VJ["merge_bias_lognormal"], "d", "Monte Carlo mean minus the length obtained from the mean durations: the bias from merging parallel paths (A-1371, c)")
    put("sched.p80_length_days.common_cause", VJ["conf_p80_rho06"], "d", f"P80 of the project length with a shared log-factor, correlation {c.SCH['rho_grid'][2]} (A-1371, c)")
    put("sched.expected_delay_days.lognormal", VJ["delay_expected_lognormal"], "d", f"E[(T - {c.DLY['due_day']:g})+], same histories; the plan itself shows zero delay (A-1372, c)")
    put("sched.announce_date_days.fractile", VJ["delay_D_star"], "d",
        f"quantile of the project length at standby/(standby + early) = {VJ['delay_fractile']:.4f}; batch se {VJ['delay_D_star_se']:.3f} d (A-1372, c)")
    put("fcr.full_cost_Mcu_per_a.at_rate_ch5", VJ["fcr_total_008"], "Mcu/a", "NEA elements A to E for the reactor at Chapter 5's rate: capital annuity, overhead, operations, decommissioning sinking fund (Chapter 68 basis), specific (A-1368, c)")
    put("fcr.allocation_highest_over_lowest", VJ["alloc_ratio"], "-", "therapy mission's allocated cost under the dearest key over the cheapest of five keys (A-1368, c)")
    put("fcr.nea_example_new_over_old.at_rate_ch68", VJ["level_ratio_005"], "-",
        f"annual cost of {c.NEA['new_Mmoney']:g} over {c.NEA['new_life_a']} a divided by {c.NEA['old_Mmoney']:g} over {c.NEA['old_life_a']} a, from NEA 6985 section 10 (b), at Chapter 68's rate; undiscounted this is {VJ['level_ratio_0']:.3f}")
    put("fcr.decommissioning_payment_Mcu_per_a.at_rate_ch68", VJ["decom_P_005"], "Mcu/a", f"level sinking-fund payment for {c.FCR['liability_fraction_of_capex']:.0%} of the reactor capex over 40 a; ratio to the liability is Chapter 68's key (A-1368, c)")
    put("maint.pv_saving_age_policy.at_rate_ch5", VJ["maint_pv_saving_008"], "Mcu", f"annual saving of Chapter 66's age policy against run to failure for {c.MNT['pumps']} pumps, times a(0.08, {c.MNT['life_a']}) (A-1370 c; Chapter 66 policy keys, m)")
    put("maint.pooled_spares_net_saving_Mcu_per_a.at_rate_ch5", VJ["maint_pool_saving_008"], "Mcu/a", f"separate stock {int(c.H66['spares.split_stock_for_target']['value'])} (Chapter 66) minus pooled {int(c.H62['spares.count_for_target']['value'])} (Chapter 62), holding cost, minus assumed transfers (A-1370, c)")
    put("options.staged_expected_value_Mcu", VJ["tree_ev_staged"], "Mcu", "expected present value of the staged plan over three scenarios (A-1373, c); rate Chapter 5's")
    put("options.value_of_perfect_information_Mcu", VJ["tree_evpi"], "Mcu", "expected value with the best plan per scenario minus the best plan chosen now (A-1373, c)")
    put("options.value_of_flexibility_Mcu", VJ["tree_flex"], "Mcu", "staged minus the better of large and small, expected values (A-1373, c)")
    put("options.value_of_waiting_Mcu", VJ["lat_wait_value"], "Mcu", f"American lattice value, 800 steps, minus the static NPV; sigma {c.LAT['sigma']}, cash-flow yield {VJ['lat_delta']:.4f} per a (A-1374 c; U-684)")
    # two results of this chapter read by Chapter 70 (prefix ds11 kept for its readers); no input of their own
    sc = json.load(open(os.path.join(ROOT, "companion", "ch69", "expected", "ds11.json"), encoding="utf-8"))["sched"]
    put("ds11.schedule.gap_over_plan_days", sc["gap"], "d",
        f"sched.mean_length_days.lognormal ({sc['mc69']:.3f} d, m) minus Chapter 62's chain.length_days ({sc['plan']:.1f} d, m)")
    put("ds11.schedule.two_means_difference_over_ch62_se", sc["z_two"], "-",
        f"({sc['mc69']:.3f} - {sc['mc62']:.3f}) d over Chapter 62's se {sc['se62']:.4f} d: the two Monte Carlo means of ONE quantity (n 200000 and n 20000), both m")
    return out


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    print(len(d), "keys")
