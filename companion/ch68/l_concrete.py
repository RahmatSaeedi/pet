r"""Lesson d-concrete: the pool-wall concrete: face activity, depth profile, and the spread of relaxation lengths."""
import math

import common as c
import inventory as inv
import model as m
import plan

CON = c.A("concrete")
REFS = plan.refs()

if __name__ == "__main__":
    r = c.Report()
    r.line("Lesson d-concrete: pool-wall concrete (Chapter 24 flux, Chapter 59 functions)")
    r.kv("fast flux at the core edge (Ch 24 via Ch 32)", c.PHI_FAST_EDGE, ".4e", "n/(cm2 s)")
    r.kv("water relaxation length (Ch 24)", c.WATER_RELAX_CM, ".2f", "cm")
    r.kv("kappa = thermal / fast at the face (A-1344)", CON["kappa_th_over_fast"], ".2f")
    r.kv("concrete decade, Ch 24", f"{c.CONC_DECADE_CM[0]} to {c.CONC_DECADE_CM[1]}", "", "cm")
    r.kv("1/e length from the Ch 24 decade, low", plan.CONC_RELAX["ch24_lo"], ".2f", "cm")
    r.kv("1/e length from the Ch 24 decade, high", plan.CONC_RELAX["ch24_hi"], ".2f", "cm")
    r.kv("Chapter 59 placeholder length", plan.CONC_RELAX["ch59"], ".1f", "cm")
    r.line()
    rows = []
    for g in c.GAPS_CM:
        f = inv.concrete_face(g, CON["kappa_th_over_fast"])
        s0 = m.sum_of_fractions({k: f[k] for k in ("Co-60", "Eu-152")}, REFS)
        rows.append([g, f["phi_fast"], f["phi_th"], f["Co-60"], f["Eu-152"], s0])
    r.table(["water cm", "phi fast", "phi th", "Co-60", "Eu-152", "S0"], rows, [".0f"] + [".2e"] * 5)
    r.line()
    rows = []
    for k in CON["kappa_sweep"]:
        f = inv.concrete_face(CON["base_gap_cm"], k)
        s0 = m.sum_of_fractions({kk: f[kk] for kk in ("Co-60", "Eu-152")}, REFS)
        rows.append([k, f["Co-60"], f["Eu-152"], s0, m.depth_to_reference(s0, 1.0, plan.CONC_RELAX["base"])])
    r.table(["kappa", "Co-60", "Eu-152", "S0", "depth cm"], rows, [".2f", ".2e", ".2e", ".2e", ".1f"])
    r.line()
    rows = []
    for nm, L in plan.CONC_RELAX.items():
        st = plan.concrete_stream(0.0, relax_cm=L)
        rows.append([nm, L, st["depth_cm"], st["mass_kg"] / 1000.0, st["volume_m3"], st["S"], st["class"]])
    r.table(["length", "L cm", "depth cm", "mass t", "vol m3", "S mean", "class"], rows,
            ["s", ".2f", ".1f", ".1f", ".1f", ".1f", "s"])
    r.line()
    rows = []
    for tr, eu in (("co_ordinary", "eu_ordinary"), ("co_selected", "eu_selected")):
        f = inv.concrete_face(CON["base_gap_cm"], CON["kappa_th_over_fast"], 0.0, tr, eu)
        st = plan.concrete_stream(0.0, trace=tr, eu_trace=eu)
        rows.append([tr, f["Co-60"], f["Eu-152"], st["depth_cm"], st["mass_kg"] / 1000.0])
    r.table(["trace set", "Co-60", "Eu-152", "depth cm", "mass t"], rows, ["s", ".2e", ".2e", ".1f", ".1f"])
    r.line()
    rows = []
    for t in c.A("deferral_grid"):
        f = inv.concrete_face(CON["base_gap_cm"], CON["kappa_th_over_fast"], t)
        s0 = m.sum_of_fractions({k: f[k] for k in ("Co-60", "Eu-152")}, REFS)
        st = plan.concrete_stream(t)
        rows.append([t, f["Co-60"], f["Eu-152"], s0, st["depth_cm"], st["mass_kg"] / 1000.0])
    r.table(["T a", "Co-60", "Eu-152", "S0", "depth cm", "mass t"], rows, [".0f", ".2e", ".2e", ".2e", ".1f", ".1f"])
    r.line()
    f0 = inv.concrete_face(CON["base_gap_cm"], CON["kappa_th_over_fast"])
    r.kv("Eu-152 half-life (Ch 59 library)", c.EU_HALF_A, ".3f", "a")
    r.kv("Eu-152 / Co-60 at shutdown", f0["Eu-152"] / f0["Co-60"], ".3f")
    c.save(r, "l_concrete")
