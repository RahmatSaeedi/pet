r"""Chapter 71 hand-over: RESULTS only, six fields per key.  Every key is the book's own arithmetic (tag m); each
note is GENERATED from the variables that compute the value and names each input's tag.  The inputs are Chapter 5's
register (A-083 ... A-094, tag c) and the keys of other chapters read by name; this chapter's own rules and
grids (register group opt71, A-1400 ... A-1406, tag c) are not published here.  Rates are named by the chapter
that owns them (ch68 0.05, ch43 0.07, ch5 0.08).  Nothing here is a price, a limit, a design value, a
recommendation or an adequacy claim.  Raw strings only."""
import json
import os

import common as c
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch71", "expected", "handover.json")
SRC = "Chapter 71 comparison of the three options defined in Chapter 5 (register group opt71, A-1400 ... A-1406, tag c); the inputs are Chapter 5's register and programs (tag c) unless the extra clause below names another owner and its tag"
RET = c.RET


def build():
    V = json.load(open(os.path.join(ROOT, "companion", "ch71", "expected", "valid.json"), encoding="utf-8"))
    out = {}

    def put(key, value, unit, note, extra=""):
        """extra names the other owner chapters read for THIS key and each one's tag (D-929: source is per key)."""
        src = SRC + ("; " + extra if extra else "")
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": src, "retrieved": RET}

    n = int(c.A("weight_families")["dirichlet_n"])
    W = "Chapter 5 weights (A-084, c)"
    put("rank.margin_B_over_C.base", V["margin_BC_base"], "score points",
        f"sum of weight x (B score - C score) over seven criteria, {W}; equals 4 x (weight of the three burden rows minus weight of breadth and strategic) because the seven score differences are 0, 0, -4, +4, +4, +4, -4 (Chapter 5 scores: two computed, five judged, c)")
    put("rank.flip_weight_move_B_over_C.base", V["flip_BC_base"], "weight",
        f"weight that must move from the burden group to the reach group to tie B and C: margin {V['margin_BC_base']:.4f} over the range 8 of the score differences; base weights")
    put("rank.p_B_beats_C.dirichlet50", V["dir50_pexact"], "probability",
        f"exact probability that B stands above C for Dirichlet weight vectors of concentration {c.CONC:g} (Chapter 5 A-094, c) about the base weights; {n} sampled vectors give {V['dir50_pmc']:.4f} (se {V['dir50_se']:.5f}); scores held at Chapter 5's values")
    U_ = "every weighting of the rows equally likely (a choice, not data), Chapter 5 scores held; one million draws, se at most 0.0005"
    put("rank.share_of_all_weightings_first.buy", V["puz_all_buy"], "fraction", "option A first, seven rows; " + U_)
    put("rank.share_of_all_weightings_first.cyclotron", V["puz_exact"], "fraction", f"option B first, seven rows; by integration, sampled value {V['puz_all_cyc']:.5f}")
    put("rank.share_of_all_weightings_first.cyclotron_and_reactor", V["puz_all_rea"], "fraction", "option C first, seven rows; " + U_)
    put("rank.largest_lead_of_cyclotron_over_both", V["puz_lead"], "score points", "largest lead of option B over the better of A and C for any weights >= 0 (linear programme), Chapter 5 scores")
    put("rank.doses_a_year_where_B_passes_A.base", V["les_vol"], "doses/a",
        f"doses a year above which the total of B exceeds that of A, base weights, only the cost row recomputed (rate {c.RATES['ch5']}, Chapter 5 costs, c); above the volume of equal cost per dose, which Chapter 69 publishes")
    put("value.requirement_Mcu_per_a.at_rate_ch5", V["val_req_ch5"], "Mcu/a",
        f"annual cost of the reactor increment, if one were built (Chapter 5 c: capex 260, fixed 16, 40 a), at the rate of Chapter 5 {c.RATES['ch5']}, with no share charged to PET: what its other missions must bring for C to cost no more than B; a REQUIREMENT, not a forecast (U-703)")
    put("supply.lost_appointments_A_minus_B", V["les_dlost_ccf"], "appointments/a",
        f"lost appointments a year, option A (two like suppliers, beta {c.BETA}) minus option B (cyclotron and one supplier, beta 0.02), common cause in BOTH; Chapter 5 availabilities (A-083, c), {c.WORK_DAYS} working days; linear in the days without FDG, an assumption")
    ex59 = "Chapter 59 key decom.removal_depth_ordinary_no_wait_envelope_cm, vault.concrete_mass_t and vault.concrete_volume_m3 (tag m) and Chapter 59's printed l_decom output (active area, wait to zero depth; read by label); Chapter 68 keys waste.container_volume_total_m3.shutdown, waste.mass_total_t.shutdown and clock.grid.years_to_gamma_class_C (tag m)"
    TG59 = ("; tags: the Chapter 59 keys and the Chapter 68 keys are m (computed by those chapters); the inputs under them are c (teaching: ordinary concrete, 20 a at 500 h/a, the 15 cm exponential length A-1166, the 1 Bq/g reference that is not a clearance level); this chapter's ratio, geometric mean and margin are m, and Chapter 5's judged score 6 and the base weights are c (A-084)")
    _put = put
    def put(key, value, unit, note, extra=""):
        _put(key, value, unit, note + (TG59 if key.startswith("burden.") else ""), extra=extra)
    put("burden.cyclotron_activated_concrete_m3", V["bur_V_cyc"], "m3",
        "Chapter 59's ACTIVATED-CONCRETE removal envelope for the cyclotron VAULT: ordinary concrete, no wait, 20 a at 500 h/a, 48 m2 active area, depth of all nuclides together (A-1166 exponential length 15 cm, teaching; reference 1 Bq/g is NOT a clearance level); in-place concrete, floor not counted, a teaching envelope and not a design value", extra=ex59)
    put("burden.cyclotron_activated_concrete_t", V["bur_M_cyc"], "t", "same estimand as the volume key above times Chapter 59's concrete density (2.3 t per m3)", extra=ex59)
    put("burden.cyclotron_years_to_zero_removal", V["bur_T_cyc"], "a", "Chapter 59: years of waiting until the removal depth of ALL nuclides together is zero (sum rule, flux x 1; 1 Bq/g is a reference, not a clearance level); a different estimand from Chapter 68's years to gamma class C", extra=ex59)
    return out


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    print(len(d), "keys")
