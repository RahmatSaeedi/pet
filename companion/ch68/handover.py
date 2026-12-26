r"""Chapter 68 hand-over: RESULTS only, six fields per key.  Every key is this book's own arithmetic (tag m); each
note and each source is built from the variables that compute the value (D-929(b)), so a key's source names
only what that key consumed.  The register inputs (A-1340 ... A-1352, tag c) stay in the register.  Nothing here
is a design value, a limit, a clearance level, a cost estimate or an adequacy claim.  Raw strings only."""
import json
import math
import os

import common as c
import inventory as inv
import l_cut
import l_fuel
import l_steel
import model as m
import plan

JSON = os.path.join(c.ROOT, "companion", "ch68", "expected", "handover.json")
RET = c.RETRIEVED
out = {}

DAT = "half-lives and Co-59 cross sections of the book data (a)"
REG = "A-1341 components, A-1342 impurities, A-1343 thermal cross sections (b)"
FLX = "position fluxes spectra06 (Chapter 6, c)"
CH14 = "Chapter 14 cycle, outage and cycles per year (m)"
# A-474's 40 a is Chapter 24's TEACHING exposure life of the pool concrete wall, tag c, not a benchmark value
# and not an operating life published anywhere: this chapter reuses the SAME NUMBER for a different quantity
# (the reactor's operating life, 310 cycles) and the notes say so.  The 304L nominal composition (A-468) and the
# Al-6061 trace levels are teaching values too; only the nickel thermal cross sections are read data.
CH24 = ("Chapter 24 pool-wall exposure life 40 a (A-474, c) reused here as the operating life; "
        "304L nominal composition (A-468, c); nickel thermal cross sections materials24.ni_thermal (b)")


def put(key, value, unit, note, srcs, tag="m"):
    out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                "source": "Chapter 68 teaching model; inputs: " + "; ".join(srcs), "retrieved": RET}


# ---- inventory at final shutdown
N10_BE, N40_BE, F_BE = inv.be_tritium_extension()
for part, nuc in (("grid", "Co-60"), ("grid", "Fe-55"), ("grid", "Mn-54"), ("grid", "Ni-63"), ("grid", "Ni-59"),
                  ("tubes", "Co-60"), ("reflbox", "Co-60"), ("graphite", "C-14"), ("beryllium", "H-3")):
    pos = inv.pos_of(part)
    v = inv.component(part)[nuc]
    comp = inv.COMP[part]
    extra = ("; tritium read from the Chapter 24 table at 10 a (m), NOT recomputed, and that table STOPS at 10 a while "
             f"this chapter's life is {c.LIFE_A:.0f} a, so this value is a LOWER BOUND: continuing Chapter 24's own 5 a and "
             f"10 a rows at constant production gives {N40_BE:.3e} /cm3 at {c.LIFE_A:.0f} a against {N10_BE:.3e} /cm3 at 10 a, "
             f"i.e. the bound is low by about {F_BE:.2f}x (U-673)" if nuc == "H-3" else
             f"; {inv.K_CYCLES} cycles of {c.FPD_CYCLE:.2f} d with {c.OUTAGE_D:.0f} d outage between them (Chapter 14)")
    put(f"inventory.{part}.{nuc}_Bq_per_g", v, "Bq/g",
        f"mass-averaged activity of the {part} ({comp['material']}) at final shutdown; position {pos['name']} thermal flux "
        f"{pos['phi_th']:.3e} n/(cm2 s) (flux factor {comp['flux_factor']} of A-1341){extra}; the target is used up during the "
        f"life and this is counted; C-14 comes from N-14 and C-13; the invented trace contents of A-1342 enter linearly (c)",
        [DAT, REG, FLX, CH14, CH24] if nuc != "H-3" else [REG, "Chapter 24 tritium table l_be_chain (m)", DAT])
tot = 0.0
for n, comp in inv.COMP.items():
    tot += sum(inv.component(n).values()) * comp["mass_kg"] * 1000.0 / 1e12
_be = inv.component("beryllium")["H-3"] * inv.COMP["beryllium"]["mass_kg"] * 1000.0 / 1e12
put("inventory.total_TBq_at_shutdown", tot, "TBq",
    f"sum over the five component types and all products; beryllium tritium is {_be / tot:.3f} of it. This total is a "
    f"LOWER BOUND, because the tritium term is the 10 a row of Chapter 24's table against a {c.LIFE_A:.0f} a life "
    f"(see inventory.beryllium.H-3_Bq_per_g): with that term raised by its own {F_BE:.2f}x extension the total would be "
    f"{(tot - _be + _be * F_BE) / tot:.2f}x this value (U-673)", [REG, DAT, FLX, CH14])

# ---- clock
put("clock.grid.years_to_gamma_class_C", l_steel.time_to("grid", plan.DEC[2], True), "a",
    f"deferral at which the gamma sum of fractions of the grid falls to {plan.DEC[2]:g} (class D to C boundary of A-1345); "
    "reference concentrations are teaching values, not limits", ["A-1345 reference concentrations (c)", DAT, REG])
put("clock.grid.years_Ni-63_alone_to_class_C", math.log2(inv.component("grid")["Ni-63"] / plan.REF["Ni-63"] / plan.DEC[2]) * c.half_a("Ni-63"), "a",
    "Ni-63 alone: half-lives from its shutdown sum of fractions down to the class D to C boundary times its half-life (a)",
    ["A-1345 reference concentrations (c)", DAT])

# ---- concrete
fc = inv.concrete_face(plan.CON["base_gap_cm"], plan.CON["kappa_th_over_fast"])
put("concrete.face.Co-60_Bq_per_g", fc["Co-60"], "Bq/g",
    f"pool-wall face behind {plan.CON['base_gap_cm']:.0f} cm of water, kappa {plan.CON['kappa_th_over_fast']} thermal over fast (A-1344, c); "
    f"fast flux {fc['phi_fast']:.3e} from Chapter 24 attenuation; trace Co {c.TRC['co_ordinary']:g} (Chapter 59, c)",
    ["Chapter 24 fast flux at the core edge and water relaxation length (m)", "A-1344 (c)", "Chapter 59 traces and activity_after (c, m)"])
put("concrete.face.Eu-152_Bq_per_g", fc["Eu-152"], "Bq/g",
    f"same face; Eu trace {c.TRC['eu_ordinary']:g} (Chapter 59, c), Eu-151 sigma {c.EU['sigma_b']:g} b (Chapter 59, c)",
    ["Chapter 24 fast flux (m)", "A-1344 (c)", "Chapter 59 Eu-152 constants (c)"])
for nm in ("base", "ch24_lo", "ch59"):
    st = plan.concrete_stream(0.0, relax_cm=plan.CONC_RELAX[nm])
    put(f"concrete.removal_depth_cm.{nm}", st["depth_cm"], "cm",
        f"depth at which the sum of fractions falls to 1 with a 1/e length of {plan.CONC_RELAX[nm]:.2f} cm "
        + {"base": "(A-1344; round value beside 10.8 cm in NUREG/CR-3474 Table 5.4 and 1/Sigma_R of Chapter 33); this is the depth "
                   "used in the waste, cost and design lessons since 2026-12-24",
           "ch24_lo": "(12 cm per decade of the FAST flux, Chapter 24): comparison only, the base of the first draft",
           "ch59": "(the teaching length of Chapter 59): comparison only"}[nm],
        ["concrete face (m)", "A-1345 (c)", {"base": "A-1344 (c)", "ch24_lo": "Chapter 24 concrete decade (b)", "ch59": "Chapter 59 activation_profile (c)"}[nm]])

# ---- waste
sts = plan.streams(0.0)
put("waste.container_volume_total_m3.shutdown", sum(s["volume_m3"] for s in sts), "m3",
    "sum of mass / (density x bulk fill) over the six streams; fills of A-1346 are invented",
    ["A-1346 packing (c)", REG, "densities, all (b): 304L and Be from Chapter 24, Al-6061 from the Chapter 23 overlay, "
                                "graphite from the main register, concrete from the Chapter 34 NIST overlay"])
put("waste.mass_total_t.shutdown", sum(s["mass_kg"] for s in sts) / 1000.0, "t",
    f"metal and moderator masses of A-1341 plus the concrete above the invented reference with a 1/e length of {plan.CONC_RELAX['base']:.0f} cm (5.21 cm in the first draft: 32.3 t)", [REG, "A-1344 (c)"])

# ---- cutting
put("cut.piece_activity_MBq.shutdown", l_cut.piece_MBq(0.0), "MBq",
    f"{l_cut.CUT['piece_mass_kg']:.0f} kg of grid steel, Co-60 only", [REG, DAT, FLX, CH14])
for en in ("1MeV", "2MeV"):
    put(f"cut.water_depth_model_m.{en}.shutdown", l_cut.depth(0.0, en, "frozen"), "m",
        f"smallest water depth that brings the piece to {l_cut.CUT['reference_kerma_uGy_h']:g} uGy/h (A-1350, c) with gammaK.Co-60 "
        f"({l_cut.GAMMA:.5f}) of Chapter 32 and the water mu and G-P buildup of Chapter 33 at {en.replace('MeV', ' MeV')} "
        f"(mu {l_cut.mu_of(en):.5f}/cm, no coherent scattering, SAME producer); buildup held at its 10 mfp value beyond 10 mfp "
        "(Chapter 33 tabulates to 10 mfp), so the depth is low with respect to buildup; absorption in the piece itself is ignored and acts the other way, so this is no bound (each factor 2 in the source is 10 to 14 cm of water); the 1.17 and 1.33 MeV lines lie between 1 and 2 MeV",
        ["gammaK.Co-60 (Chapter 32, m)", "attenuation.water mu_per_cm_no_coherent (Chapter 33, m)", "gp.water buildup parameters (Chapter 33, m)", "A-1350 (c)"])

# ---- fuel
put("pool.decay_power_W.at_shutdown", l_fuel.pool_power_W(0.0), "W",
    f"{c.ELEMENTS_PER_YEAR:.2f} elements per year discharged uniformly over {c.STORAGE_A:.0f} a (Chapter 14), power per element from the "
    "Chapter 22 table (log-log pieces between its six rows); TOTAL decay power, not photon power",
    ["Chapter 14 elements per year and storage time (m)", "Chapter 22 l_storage_a table (m)"])
put("pool.photon_over_total.at_10a", l_fuel.P_PHOTON[-1] / l_fuel.P_TOT[-1], "-",
    "photon power of one element (Chapter 32) divided by its TOTAL decay power (Chapter 22) after 10 a of cooling; the "
    "percentage base is the Chapter 22 total. The age is in the key NAME, not 'the last row of the table': the Chapter 22 "
    "table could be extended without changing what this key is about",
    ["spent.photon_power_per_element.cooling_10_a (Chapter 32, m)", "Chapter 22 table (m)"])

# ---- cost and funding (relative units)
w0 = plan.smooth_work(plan.streams(0.0))
put("cost.work_relative_units.immediate", w0, "relative units",
    f"labour plus disposal times (1 + {plan.COST['fixed_fraction']}); hours and disposal grow with a power of the sum of fractions, no classes (main form since 2026-12-24); RELATIVE units, not an estimate; estimating belongs to Chapter 69",
    ["A-1347 cost parameters (c)", "A-1345 (c)", "A-1346 (c)", REG])
for t in (c.A("deferral_grid")[3],):
    put(f"cost.work_over_immediate.deferral_{t:g}a", plan.smooth_work(plan.streams(t)) / w0, "-",
        f"deferral {t:g} a (on the A-1340 grid): cost of dismantling at that deferral over the immediate cost, form without classes; surveillance not included. "
        "The deferral itself is in the key NAME, not an index into the grid: editing the grid must not change what this key is about",
        ["A-1347 (c)", "A-1345 (c)", "A-1340 deferral grid (c)", DAT])
# Chapter 69 OWNS the discounting machinery and publishes the present-value factor at all three rates, so this
# chapter does NOT publish one: the factor it uses is carried in the BASIS of the payment key, generated from
# the same r and T that compute the payment, so note and value cannot drift apart (D-929(b), D-942's one owner).
FUND_SRC = [f"Chapter 24 pool-wall exposure life {c.LIFE_A:.0f} a (A-474, c), reused here as the FUND HORIZON, "
            f"and Chapter 24's own discount rate {c.RATE24} (A-476, c)"]
put("fund.payment_over_liability_per_a.base_rate", m.sinking_payment(1.0, c.RATE24, c.LIFE_A), "1/a",
    f"level end-of-year payment over a {c.LIFE_A:.0f} a horizon at r = {c.RATE24}, as a fraction of the liability. "
    f"BASIS: r = {c.RATE24} and T = {c.LIFE_A:.0f} a, so (1+r)^T = {(1.0 + c.RATE24) ** c.LIFE_A:.4f} and the "
    f"present-value factor (1+r)^-T of the same r and T is {m.pv_factor(c.RATE24, c.LIFE_A):.6f}; it is printed in "
    "l_fund.txt and is NOT a published key of this chapter, because Chapter 69 owns the discounting machinery and "
    "publishes the factor at all three of the book's rates", FUND_SRC)
put("fund.shortfall_over_liability.low_realised_rate", 1.0 - m.fund_balance(m.sinking_payment(1.0, c.RATE24, c.LIFE_A), 0.03, c.LIFE_A), "-",
    f"payments set at {c.RATE24} then earning 0.03 (an input of this lesson, c)", FUND_SRC)

# ---- records and survey
lo0, hi0 = c.A("records")["co_wppm_range_without_records"]
sig0 = m.log_uniform_sigma(lo0, hi0)
put("records.p95_over_median.no_records", (hi0 / lo0) ** 0.45, "-",
    f"exact quantile of a log-uniform content between {lo0:g} and {hi0:g} ppm, the range of eight measured 304 steels (A-1349, b); "
    f"the shape is an assumption (c); normal approximation in ln: {math.exp(1.645 * sig0):.3f}",
    ["A-1349 records (c)"])
put("records.p95_over_median.certificate", math.exp(1.645 * c.A("records")["co_relative_spread_with_certificate"]), "-",
    f"certificate spread {c.A('records')['co_relative_spread_with_certificate']} (A-1349, c)", ["A-1349 records (c)"])
M30 = c.load(30, "model")
sv = c.A("survey")
_, _, ld = M30.currie(sv["background_counts"][1], 1.0, 1.645, 1.645)
put("survey.detection_limit_Bq_per_g.middle_background", ld / (sv["gamma_efficiency"] * sv["gamma_yield"] * sv["live_time_s"]) / sv["sample_masses_g"], "Bq/g",
    f"Chapter 30 Currie L_D at background {sv['background_counts'][1]:g} counts / (efficiency {sv['gamma_efficiency']} x yield x {sv['live_time_s']:g} s) / {sv['sample_masses_g']:g} g (A-1351, c)",
    ["Chapter 30 currie (m)", "A-1351 (c)"])

import l_design
import l_twowalls as z
put("waiting.pool_wall.depth_left_over_depth_today.30a", z.depth(z.CO, z.EU, 1.0, z.T) / z.depth(z.CO, z.EU, 1.0, 0.0), "-",
    "share of the pool-wall depth above the invented reference that is left after 30 a; does not depend on the 1/e length",
    ["concrete face (m)", "A-1345 (c)", DAT])
put("waiting.bill_over_today.both.30a", z.bill(z.W_MAIN, z.S, z.R, z.T), "-", "money needed today for the work after 30 a at a real rate of 0.05, guard included, over the work of today; relative units, invented cost table, form without classes",
    ["A-1347 (c)", "A-1353 (c)"])
put("waiting.bill_over_today.interest_alone.30a", z.bill(1.0, z.S, z.R, z.T), "-", "the same for work that does not become smaller at all (a wall of stone)", ["A-1347 (c)", "A-1353 (c)"])
put("design.concrete_traces_tenth.equal_waiting_a", l_design.wait_for(l_design.S0 / 10.0), "a",
    "years of waiting that bring the pool wall to the index it would have today with a tenth of cobalt and europium", ["concrete face (m)", DAT])

if __name__ == "__main__":
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, ensure_ascii=False, indent=1)
    r = c.Report()
    r.kv("published keys", len(out), "d")
    for k, v in out.items():
        r.line(f"{k[:50]:50s} {v['value']:.5g}"[:78])
    c.save(r, "handover")
