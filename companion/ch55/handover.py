r"""Chapter 55 hand-over: RESULTS read by name by later chapters (six fields per key).

The tag is authored per value: every key is this book's own arithmetic, hence m; each note names
its inputs.  NOTHING HERE IS A LIMIT, A CLEARANCE LEVEL, A DISCHARGE VALUE OR A STORAGE PERIOD:
the levels are invented numbers (U-541).  Notes are built from the variables that compute."""
from __future__ import annotations

import json
import os

import common as c

JSON = os.path.join(c.ROOT, "companion", "ch55", "expected", "handover.json")
RETRIEVED = "2026-12-24"
SRC = "Chapter 55 teaching models (register group waste, A-1080 ... A-1099, tags c and b; half-lives tag a)"


# [start: build]
def build() -> dict:
    out = {}
    with open(os.path.join(c.ROOT, "companion", "ch55", "expected", "checks.json"), encoding="utf-8") as fh:
        V = json.load(fh)

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SRC, "retrieved": RETRIEVED}

    S, Lq, R, G = c.SOL, c.LIQ, c.RES, c.GEN
    basis = (f"F-18 on arrival at the hot cell: {c.BATCH_GBQ:.3f} GBq a batch (Chapter 32 FDG batch, tag c), "
             f"{c.STR['workdays_per_week']} batches a week")
    inv = "an INVENTED level (tag c), not a clearance or discharge level"
    put("dry_bin.F18_concentration", V["bin_C"], "Bq/g",
        f"{basis}; {c.STR['solid_waste_fraction']} of it in {V['bin_kg']:.1f} kg, all counted at one moment (no decay inside the week)")
    put("dry_bin.F18_storage_time_d", V["bin_h"] / 24, "d", f"half-life times log2(C/L), L = {c.L1} Bq/g, {inv}")
    put("dry_bin.drums_per_year_compacted", V["drums_comp"], "1",
        f"volume reduction {S['vrf_compaction']:.0f}; {S['bags_per_week']} bags of {S['bag_volume_L']:.0f} L a week, "
        f"{S['working_weeks_per_year']} weeks; drums of {S['drum_volume_L']:.0f} L filled to {S['drum_fill_fraction']}")
    put("dry_bin.drums_per_year_loose", V["drums_loose"], "1", "same inputs, no compaction")
    put("tank.hold_pulse_h", V["hold_all"], "h",
        f"{basis}; {c.STR['drain_fraction']} of it in {Lq['inflow_L_per_week']:.0f} L, all arriving at the moment of closing; to "
        f"{c.LL:.0f} Bq/L, {inv}; an upper bound on the hold for this activity, above the steady-inflow time by log2(lambda T_fill) half-lives")
    put("tank.hold_uniform_h", V["hold_steady"], "h", "same inputs, steady inflow through the week with decay meanwhile")
    put("generator.activity_at_disposal_GBq", V["gen_A"] / 1e9, "GBq",
        f"Ge-68 left {G['calibration_to_disposal_months']:.0f} months after a calibration of {c.GE68_A_CAL} GBq; Ga-68 stands at the same value beside it")
    # the level is written for the parent: GSR Part 3, Table I.1, footnote b
    put("generator.storage_to_placeholder_a", V["gen_a"], "a",
        f"to {c.L1} Bq/g of the parent Ge-68, {inv}, averaged over {G['body_mass_kg']} kg; Ga-68 is counted in the parent's level; not to one thousandth of the start (that is 7.4 a, Chapter 4)")
    put("resin.activity_at_replacement_MBq", V["resin_a"]["tot"] / 1e6, "MBq",
        f"Co-60, Mn-54 and Zn-65 of one bed after {V['resin_a']['t']:.0f} d at assumed pool-water concentrations (tag c); IF the reactor is built")
    put("resin.replacement_interval_d", V["resin_a"]["t"], "d",
        f"{R['replace_at_fraction_capacity']} of {R['bed_volume_L']:.0f} L x {R['capacity_eq_per_L']} eq/L over an assumed {R['ionic_load_eq_per_d']} eq/d; "
        "Chapter 50's middle load gives the interval of the next key")
    put("resin.replacement_interval_ch50_load_d", V["resin_b"]["t"], "d", "Chapter 50 key resin.anion_front_time_middle_load, read by name")
    put("resin.volume_per_year_ch50_load_L", V["resin_b"]["n"] * R["bed_volume_L"], "L/a", "beds a year at that interval times the bed volume")
    put("longlived.stock_10a_MBq", V["bud_tot"] / 1e6, "MBq",
        f"YEARLY MEAN in the store after {c.LONG['years']:.0f} a, from a smooth inflow (single foils and generators swing around it, next keys): Ge-68, Co-57 and Co-58 of one window foil a year, Co-58 and F-18 of the bin, and the resin's Co-60, Mn-54, Zn-65; "
        "Ga-68, foil products other than Co-57 and Co-58, and spent fuel are not in it")
    put("longlived.stock_10a_without_reactor_MBq", V["bud_now"] / 1e6, "MBq", "the same yearly mean without the resin")
    one = V["one"]
    why = (f"one foil a year and one generator every {one['gap_months']:.0f} months, each counted singly, plus the bin's mean; without the resin; "
           "Ge-68, Co-57, Co-58 and F-18 only")
    put("longlived.stock_10a_without_reactor_highest_MBq", one["hi"] / 1e6, "MBq", f"just after a foil and a generator came in together; {why}")
    put("longlived.stock_10a_without_reactor_lowest_MBq", one["lo"] / 1e6, "MBq", f"just before the next foil and the next generator; {why}")
    put("longlived.share_generators", V["bud_grp"]["generators"][1] / V["bud_tot"], "1", "Ge-68 share of longlived.stock_10a_MBq (yearly means)")
    put("foil.mixture_time_a", V["foil_a"], "a",
        f"Co-58 and Co-57 of Chapter 29's window foil after a year of beam, in {V['foil_g']:.3f} g, to {c.L1} Bq/g, {inv}; "
        "a LOWER bound on the real time (products of iron and tungsten, Co-56 and Co-60 are missing), looseness not known")
    put("fuel.years_to_fill_rack", V["fuel_y"], "a",
        f"rack of {c.POOL['rack_capacity_elements']} (invented) over {c.ELEMENTS_A} elements a year printed by Chapter 14; IF the reactor is built")
    put("measurement.extra_half_lives", V["meas_hl"], "1",
        f"log2(1 + k u), k = {c.MEAS['k_decision']}, relative uncertainties {c.MEAS['rel_unc_1sd']} and {c.MEAS['geometry_rel']} in quadrature")
    put("sensitivity.relative_spread_of_time", V["sens_rel"], "1",
        f"spread {c.UNC['a0_rel_1sd']} of the start over ln(C0/L), C0/L = 1e6")
    return out
# [end: build]


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    for k, v in d.items():
        print(f"{k:<44} {v['value']:.5g} {v['unit']}")
