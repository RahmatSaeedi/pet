"""Chapter 15 hand-over, read by name: the reactivity budget and the cycle,
the worths of the four rods, the power peaking, the cores of the comparison
and the seven published calculations of one core.

The older consumers (Chapters 16 to 19, 21, 24, 26, 36, 37) read the printed
outputs in expected/*.txt; those stay. Every entry here carries value, unit,
note, tag, source and retrieved (D-929). Tags are written per entry: `m` for
what this book computed, `b` for a value printed in the benchmark reports.
Teaching results of a paper core: no limit, no margin, no criterion.
Writes expected/handover.json.
"""
from __future__ import annotations

import json
import os

from common import R, BETA, model, cores, ROOT
import causes
import laboratories
import lessons_b
import montecarlo
import studies

JSON = os.path.join(ROOT, "companion", "ch15", "expected", "handover.json")
RETRIEVED = "2026-12-11"
T233 = "IAEA-TECDOC-233 (tag b): ANL keff of the LEU core, trap full of water"
T643 = "IAEA-TECDOC-643 Vol. 3 App. G-1 (tag b): LEU core, aluminium block in the trap"
MODEL = ("two-group two-dimensional core model of Chapters 11 and 15 (companion/ch15/cores.py); "
         "group constants of TECDOC-233 (tag b)")
PAPER = "teaching result for a paper core; not a margin, limit or criterion"


def build() -> dict:
    out = {}

    def put(key, value, unit, note, source, tag="m"):
        assert key not in out
        out[key] = dict(value=float(value), unit=unit, note=note, tag=tag, source=source,
                        retrieved=RETRIEVED)

    # ------------------------------------------------------ budget and cycle
    c = lessons_b.consumers()
    rows, left, days, rho_bol, cold_clean, exper, _, _ = lessons_b.budget(c)
    mw = R("hrr.power")
    base = f"start of cycle, {mw:g} MW core, all control absorbers out"
    src = T233 + "; xenon of Chapter 14 (m), temperature and power of Chapter 13 (m)"
    put("budget.excess_cold_clean", cold_clean, "delta rho",
        f"excess reactivity at 20 C without xenon, {base}; = rho of ANL's k plus the worth of "
        "equilibrium xenon", src)
    for key, v, what in (("heating", -c["temp"], "uniform heating from 20 to 38 C at zero power"),
                         ("power", -c["pdef"], f"power defect from zero to {mw:g} MW"),
                         ("xenon", c["xe"], "equilibrium xenon, worth in the core (not the share)"),
                         ("experiments", -exper, "tellurium and lutetium targets and one capsule in the trap"),
                         ("burnup", left, "what is left for the burnup of the fuel over one hot cycle")):
        put(f"budget.reduction.{key}", v, "delta rho, positive",
            f"reactivity taken from the excess by: {what}; {base}", src)
    put("budget.control_absorbers_at_start", cold_clean + c["temp"] + c["pdef"] + exper, "delta rho, positive",
        "what the control absorbers balance at the first moment at full power, before any xenon", src)
    put("cycle.hot_days.anl_reference", days, "full-power days",
        "hot cycle length ON THE BASIS OF ANL's k; the same balance with the k of seven laboratories "
        "gives the range in laboratory.*.hot_days", src)
    put("cycle.reactivity_loss_per_day", c["rate"], "delta rho per full-power day, positive",
        f"ANL's loss over the {c['step_pct']:g} % burnup step divided by the {c['days_step']:.2f} full-power days "
        "of that step (Chapter 14)", T233)

    # ------------------------------------------------------ seven laboratories
    tab = laboratories.table()
    s = laboratories.summary(tab)
    for x in tab:
        n = x["lab"]
        put(f"laboratory.{n}.k_start", x["k"], "-", "LEU benchmark core, start of cycle, equilibrium xenon, "
            "rods out, trap full of water; four decimals as printed",
            "IAEA-TECDOC-233 Table 2-16, p. 66", "b")
        put(f"laboratory.{n}.hot_days", x["days"], "full-power days",
            f"hot cycle length with the k and the burnup step of {n} and this chapter's reductions by heating, "
            "power and targets", "IAEA-TECDOC-233 Table 2-16 (tag b) and the budget above (m)")
    put("laboratory.spread_rho_start", s["spread"], "delta rho", "highest minus lowest of the seven",
        "IAEA-TECDOC-233 Table 2-16, p. 66 (tag b)")
    put("laboratory.sd_rho_start", s["sd_rho"], "delta rho", "sample standard deviation of the seven",
        "IAEA-TECDOC-233 Table 2-16, p. 66 (tag b)")
    put("laboratory.sd_burnup_step", s["sd_step"], "delta rho",
        "sample standard deviation of the loss over the burnup step, seven laboratories",
        "IAEA-TECDOC-233 Table 2-16, p. 66 (tag b)")

    # ------------------------------------------------------ rods
    cm = cores.benchmark_map()
    ctrl = cores.control_positions(cm)
    w1, w3, w4 = (-cores.worth(cm, rods) for rods in (ctrl[:1], ctrl[1:], ctrl))
    w2 = {k: -cores.worth(cm, [ctrl[0], ctrl[i]]) for k, i in
          (("across_trap", 1), ("same_side", 2), ("opposite_corners", 3))}
    fit = ("the absorption of the blades is fitted so that FOUR rods reproduce ANL's worth; "
           "start of cycle, equilibrium xenon, trap full of water")
    put("rods.four.model", w4, "delta rho, positive", fit, MODEL)
    put("rods.three.model", w3, "delta rho, positive", "any three of the four equal rods; " + fit, MODEL)
    put("rods.one_alone.model", w1, "delta rho, positive", "one rod with the other three out; " + fit, MODEL)
    put("rods.lost_with_one_missing.model", w4 - w3, "delta rho, positive",
        "worth of the fourth rod with the other three in; NOT the worth of one rod alone", MODEL)
    for k, v in w2.items():
        put(f"rods.pair.{k}.model", v, "delta rho, positive", "two rods in, two out; " + fit, MODEL)
    mc, hist = montecarlo.with_errors()
    msrc = "research/ch15-montecarlo (continuous energy, explicit blades; nuclear data ENDF/B)"
    for key, name, unit in (("four.monte_carlo_water_trap", "four rods, water trap", "delta rho, positive"),
                            ("four.monte_carlo_aluminium_trap", "four rods, aluminium trap", "delta rho, positive"),
                            ("three.monte_carlo", "three rods", "delta rho, positive"),
                            ("one_alone.monte_carlo", "one rod", "delta rho, positive"),
                            ("share_lost_with_one_missing.monte_carlo", "share of the bank lost", "-")):
        v, e = mc[name]
        put("rods." + key, v, unit, f"statistical error {e:.2g} (one standard deviation), {hist} histories per state; "
            "start of cycle, equilibrium xenon; 11 to 13 % below ANL's bank, cause not known", msrc)
    put("rods.share_lost_with_one_missing.model", 1 - w3 / w4, "-", fit, MODEL)
    kout, kin = R("hrr_safety11.rods_bol_keff")[:2]
    put("shutdown.all_rods_in", model.rho(kin) + c["xe"], "rho",
        "cold, no xenon, start of cycle, four rods in; " + PAPER, T643 + "; xenon of Chapter 14 (m)")
    put("shutdown.one_rod_out", model.rho(kout) - w3 * (model.rho(kout) - model.rho(kin)) / w4 + c["xe"], "rho",
        "the same state with three rods: ANL's bank times the model's ratio three over four; the sign of this "
        "number depends on the absolute value of k, which seven laboratories spread over "
        f"{1e5 * s['spread']:.0f} pcm; " + PAPER, T643 + "; ratio from " + MODEL)

    # ------------------------------------------------------ peaking
    et = cores.element_table(cores.solve(cm))
    for key, rc, what in (("above_trap", (2, 2), "45 % burned element above the trap"),
                          ("half_beside_trap", (3, 2), "45 % burned half element beside the trap"),
                          ("control_element", (2, 1), "control element, 25 % burned, 17 plates"),
                          ("corner", (1, 4), "5 % burned element at the corner of the core")):
        e = et[rc]
        note = f"{what}; trap full of water, rods out, horizontal plane, 12 mesh cells per lattice pitch"
        put(f"peaking.{key}.radial", e["radial"], "-", "power per plate over the core mean; " + note, MODEL)
        put(f"peaking.{key}.local", e["local"], "-",
            "largest over mean power density in the element, NOT converged with the mesh; " + note, MODEL)
        put(f"peaking.{key}.radial_local", e["rl"], "-", "product; NOT converged with the mesh; " + note, MODEL)
    limit = zero_mesh_limit(cm)
    put("peaking.largest_radial_local.zero_cell_size", limit, "-",
        "the largest product of the benchmark map, straight line through 12 and 16 cells per pitch to cell size zero",
        MODEL)
    H, delta = cores.c11.axial()
    put("peaking.axial.no_rods", 1 / model.chopped_cosine_mean(H, delta), "-",
        f"largest over mean along the fuel height of {H:g} cm, cosine with {delta:g} cm reflector saving", MODEL)

    # ------------------------------------------------------ cores compared
    bench = None
    data = causes.inputs()
    for n, v in sorted(data.items(), key=lambda kv: kv[0] != "benchmark"):
        e = v["e"]
        bench = bench or e
        tail = "two-dimensional model, bias taken off on the benchmark core (ANL)"
        put(f"core.{n}.trap_flux_relative", e["trap"] / bench["trap"], "-",
            "mean thermal flux in the trap per MW over that of the benchmark core; " + tail, MODEL)
        put(f"core.{n}.hot_days.anl_reference", e["days"], "full-power days",
            "negative: the hot core does not become critical in this calculation; " + tail, MODEL)
        put(f"core.{n}.largest_radial_local", e["rl"], "-", "12 mesh cells per pitch, not converged; " + tail, MODEL)
        put(f"core.{n}.hot_plane_heat_flux", v["hot"], "W/cm2",
            f"largest radial times local factor x mean heat flux of THIS core ({v['plates']:g} plates), without axial and "
            "engineering factors; " + tail, MODEL)
    return out


def zero_mesh_limit(cm) -> float:
    """Largest F_R x F_L of the two finest meshes, straight line to size zero."""
    (n1, a), (n2, b) = ((n, max(e["rl"] for e in cores.element_table(
        cores.solve(cm, frozenset(), 0.0, n)).values())) for n in (12, 16))
    return b + (b - a) / (1 / n1 - 1 / n2) / n2


def main():
    out = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    for k, v in out.items():
        print(f"{k:52s} {v['value']:.5g} {v['unit']} ({v['tag']})")
    print(f"{len(out)} keys, beta_eff {BETA} for dollars")


if __name__ == "__main__":
    main()
