r"""Chapter 66 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic (tag m);
each note is generated from the variables that compute the value and names each input's tag.  Inputs (register
group ops66, A-1300 ... A-1317, tag c) are not published here.  Nothing is a limit, a setpoint, a procedure,
a design value or an adequacy claim.  The tag is AUTHORED per value, never inferred.  Raw strings only."""
import json
import math
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch66", "expected", "handover.json")
SRC = "Chapter 66 teaching models (register group ops66, A-1300 ... A-1317, tag c)"
RET = c.RET


def build():
    J = json.load(open(os.path.join(ROOT, "companion", "ch66", "expected", "valid.json"), encoding="utf-8"))
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": RET}

    P = c.POL
    put("policy.optimal_age_h", J["policy_T_opt"], "h",
        f"age-replacement optimum for Weibull eta {c.BATH['weibull_eta_h']:.0f} h, k {c.BATH['weibull_k']} (Chapter 38 A-747, c) at failure/preventive cost ratio {P['cost_ratio']:g} (A-1300, c)")
    put("policy.saving_against_run_to_failure", J["policy_saving"], "fraction",
        f"1 - cost(T*)/cost(run to failure); base is the run-to-failure cost rate {J['policy_rtf'] * 1000:.4f} per 1000 h (A-1300, c)")
    put("ram.availability_inherent", J["ram_Ai"], "fraction",
        f"MTBF/(MTBF+MTTR) with MTBF {c.CY_MTBF:g} d and MTTR {c.CY_MTTR[1]:g} d read from Chapter 5 (A-093, c); the MTTR holds the waiting for parts, people and permits, so this is NOT the inherent availability in the strict sense (active repair only)")
    put("ram.availability_operational", J["ram_Ao"], "fraction",
        f"adds preventive downtime {c.MT['pm_duration_d']:g} d every {c.MT['pm_interval_d']:g} d (A-1302, c) to the Chapter 5 MTTR")
    put("chain.fdg_available_one_crew", J["chain_fdg_1"], "fraction",
        "cyclotron chain and transport both up, one repair crew, longest repair first and a short job is left for a longer one; 16-state steady state (A-1301, c; cyclotron from Chapter 5 A-093, c)")
    put("chain.reactor_product_available_one_crew", J["chain_rp_1"], "fraction",
        "reactor, processing and transport all up, one crew, longest repair first and a short job is left for a longer one (A-1301, c)")
    put("chain.fdg_available_independent", J["chain_fdg_ind"], "fraction",
        "product of the two availabilities: the limit of enough crews for every failed unit (A-1301, c)")
    put("chain.reactor_product_available_independent", J["chain_rp_ind"], "fraction",
        "product of the three availabilities: the many-crew limit (A-1301, c)")
    put("fmea.rank_flip_pairs", J["fmea_nflip"], "count",
        f"pairs of modes whose order changes when D is replaced by D squared, a monotone relabelling; eight pump modes (A-1303, c)")
    put("fmea.fleet_failures_per_year_four_pumps", 4 * J["fmea_year_rate"], "1/a",
        f"4 pumps x failure-to-run rate {c.COMP['pump_ftr_per_h']:.1e}/h (Chapter 38 A-740, c) x 8760 h")
    put("cm.first_passage_mean_d", J["cm_fpt_mean"], "d",
        f"D/nu with D {c.CM['threshold']:g} and drift {c.CM['drift_per_d']} per d (A-1305, c)")
    put("cm.first_passage_sd_d", math.sqrt(J["cm_fpt_var"]), "d",
        f"sqrt(D sigma^2/nu^3) with sigma {c.CM['process_sd']} per sqrt(d) (A-1305, c); delta method, checked by {int(J['cm_n'])} paths with se of the sample sd {J['cm_sim_sd_se']:.2f} d")
    S62 = c.data.reg("procure62.spares")
    sites = int(c.SP["pool_sites"])
    put("spares.split_stock_for_target", J["sp_sep_total"], "count",
        f"{sites} separate pools of {int(S62['n_units']) // sites} units each at target {S62['target']}, summed over the pools; "
        f"demand mean per site {J['sp_mu62'] / sites:.4f} = (n/{sites}) x lambda {S62['lam_per_year']:g}/a x lead {S62['lead_years']:g} a "
        f"(number of sites A-1306, c; the {int(S62['n_units'])}-unit fleet, the rate, the lead time and the target are Chapter 62's A-1234, c)")
    put("spares.ebo_class_stock", J["sp_ebo_class"], "count",
        f"sum of expected shortages of seven items stocked to class targets, total price {J['sp_tot_class']:.0f} relative units (A-1306, c)")
    put("spares.ebo_greedy_stock", J["sp_ebo_greedy"], "count",
        f"same items, greedy by reduction per price, budget {c.SP['price_budget']:.0f} relative units (A-1306, c)")
    put("obsolescence.last_buy_10_years", J["ob_S10"], "count",
        f"smallest S with P(N <= S) >= {c.OB['target']}, N Poisson with mean {J['ob_mu10']:.1f} (A-1308, c); NO-REPLENISHMENT convention, "
        f"in which S spares cover exactly S failures - not the open-order convention P(K < S) that Chapter 62's published key "
        f"spares.count_for_target uses, which this chapter also runs, twenty lines away, for the pipeline case")
    put("ageing.cladding_fraction_consumed_upper_end", J["ag_clad_frac"], "fraction",
        f"UPPER end of Chapter 24's oxide band: Griess hot-spot oxide {J['ag_ox']:.2f} um over one fuel residence / {c.GF['oxide_per_penetration']} um per um of metal / {c.CLAD_MM * 1000:.0f} um; Griess is extrapolated 5.45 times in heat flux in Chapter 24; a teaching trigger, not a limit (A-1309, c)")
    put("ageing.cladding_fraction_consumed_lower_end", J["ag_clad_frac_lo"], "fraction",
        f"LOWER end of the band: Pawel hot-spot oxide {J['ag_ox_lo']:.3f} um, same conversion; the two ends differ by about {J['ag_ox'] / J['ag_ox_lo']:.0f} times and Chapter 24 hands the oxide to others as a band, never one number (A-1309, c)")
    put("prog.estimated_life_sd_a", J["prog_sd_est"], "a",
        f"sd of the life estimated from {int(c.PG['n_inspections'])} inspections every {c.PG['inspect_every_a']:g} a, gauge sd {c.PG['meas_sd_mm']} mm (A-1310, c); {int(c.PG['mc_n'])} programmes, se of the mean {J['prog_mean_est_se']:.3f} a")
    put("prog.coupons_for_95_percent", J["prog_coupons95"], "count",
        f"ceil(ln 0.05/ln(1-f)) with defect fraction {c.PG['defect_fraction']} (A-1310, c)")
    put("staff.headcount_for_one_present", J["comp_n_headcount_1"], "count",
        f"smallest n with P(at least 1 present) >= {c.ST['p_target']}, each absent with probability {c.ST['p_absent']} (A-1311, c)")
    put("staff.headcount_for_three_present", J["comp_n_headcount_3"], "count",
        f"same target for a shift of {int(c.ST['shift_min'])} (A-1311, c)")
    put("records.chapman_estimate", J["comp_chapman"], "count",
        f"Chapman estimate from audits finding {int(c.RE['n1'])} and {int(c.RE['n2'])}, {int(c.RE['m'])} in common (A-1313, c; Chapter 41 estimator)")
    put("skill.refresher_interval_rare_d", J["decay_T_rare"], "d",
        f"tau ln(P0/floor) with tau {c.SK['tau_d']['rare']:g} d, P0 {c.SK['p0']}, floor {c.SK['floor']} (A-1312, c)")
    put("data.failure_rate_upper_90_per_h", J["data_hi"], "1/h",
        f"chi-square upper bound for {int(c.RD['failures'])} failures in {J['data_T']:.0f} h (A-1315, c); coverage by {int(c.RD['mc_n'])} simulated records {J['data_cov']:.3f}, se {J['data_cov_se']:.4f}")
    put("schedule.planned_outage_days_per_year", J["sched_planned_d"], "d",
        "cycles per year x outage between cycles, both read from Chapter 14's printed output")
    put("schedule.weeks_without_supply_any_placement", J["sched_weeks_ind"], "wk",
        f"52 x P(reactor down) x partner outage probability {data_q():.2f} (Chapter 27 A-531, c); reactor weekly availability from Chapter 5 (printed output of Chapter 5 WE 5-8, c)")
    put("schedule.weeks_without_supply_avoiding_partner", J["sched_weeks_avoid_ex"], "wk",
        "planned outage weeks chosen where the partner is up: only unplanned reactor weeks overlap (A-1314, c); needs the partner calendar to be known")
    return out


def data_q():
    from homayoun import data
    return float(data.reg("ch27.unit_out_probability"))


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    print(len(d), "keys")
