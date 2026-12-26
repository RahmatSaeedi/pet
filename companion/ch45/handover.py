"""Chapter 45 hand-over (read by name).

Every key carries value, unit, note, tag, source and retrieved (D-929). The tag
is AUTHORED per value (D-932a): each value is this book's own arithmetic on
teaching inputs (register group st, A-880 ... A-896, all tag c; no document was
read), so it is `m`. The note's basis is GENERATED from the variables that
compute the value (D-929b) and names each input's tag. The ground-motion
amplitude is read by name from Chapter 42 (seismic.pga_2475_a, tag m there).
These are results of teaching models: not design values, not limits.
"""
from __future__ import annotations

import json
import os

import common as c
import model as m
from homayoun.report import ROOT

JSON = os.path.join(ROOT, "companion", "ch45", "expected", "handover.json")
RETRIEVED = "2026-12-04"
SRC = "Chapter 45 teaching models (register st, tag c inputs; PGA read from Chapter 42)"
# Authored per key (D-929): which inputs the value rests on.
SOURCES = {
    "modal.bldg3.f1": "Chapter 45 pure k/m eigenproblem of the three-storey shear building (A-882, tag c); no ground motion enters",
    "modal.bldg3.eff_mass_fraction_1": "Chapter 45 mode shape of the three-storey building (A-882, tag c); a mass ratio, no ground motion enters",
    "anchor.skid.uplift_onset": "Chapter 45 pure geometry and statics of the skid (A-887, tag c); no ground motion enters",
    "isrs.top_floor_zpa_over_ground": "Chapter 45 ratio of two accelerations of the same record, so the Chapter 42 PGA cancels (A-882, A-883, tag c)",
    "combination.directional_rule_over_srss": "Chapter 45 combination rule on teaching component forces (A-886, tag c); no ground motion enters",
    "loads.gamma_L": "Chapter 45 design-point reliability on teaching load statistics (A-885, tag c); no ground motion enters",
    "category.median_capacity_over_design_SC_D": "Chapter 45 power-law slope of the Chapter 42 hazard curve (tag m there) with teaching beta and failure target (A-891, tag c)",
    "ssi.period_ratio_vs400": "Chapter 45 soil-column model (A-884, tag c); no ground motion enters",
    "ssi.zeta_eff_vs400": "Chapter 45 soil-column model with radiation dashpots (A-884, A-883, tag c); no ground motion enters",
    "damping.spectrum_exponent_2_to_5": "Chapter 45 ratio of two spectra of one record (A-880, A-883, tag c); the Chapter 42 PGA scales both and cancels",
}


# [start: build]
def build() -> dict:
    V = json.load(open(os.path.join(ROOT, "companion", "ch45", "expected", "valid.json"), encoding="utf-8"))
    out = {}
    pga = f"peak ground acceleration {c.PGA_G:.4f} g read from Chapter 42 (tag m there)"
    rec = f"synthetic record of {c.R('ground_motion')['n_comp']} harmonics, seed {c.R('ground_motion')['seed']} (tag c, A-880), scaled to the {pga}"
    sk = c.R("skid")
    soil = c.R("soil")

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": "m", "source": SOURCES.get(key, SRC), "retrieved": RETRIEVED}

    put("spectrum.peak_Sa_5pct", V["spec_peak_sa_g"], "g",
        f"peak pseudo-acceleration of the 5 percent spectrum of the {rec}, at T = {V['spec_peak_T']:.3f} s; one realisation, not a design spectrum")
    put("spectrum.peak_over_pga", V["spec_amp"], "1",
        f"same peak divided by the {pga}; one realisation (the mean over 40 other records of the same recipe is larger, lesson j-tuned)")
    put("modal.bldg3.f1", V["mdof3_f1"], "Hz",
        f"first frequency of the three-storey shear building (masses and stiffnesses tag c, A-882); omega_1 = {V['mdof3_f1'] * 2 * 3.141592653589793:.4f} rad/s")
    put("modal.bldg3.eff_mass_fraction_1", V["mdof3_meff1"], "1",
        "effective modal mass of mode 1 over total mass for the same building (A-882)")
    put("modal.bldg3.base_shear_cqc", V["modal_vb_cqc"], "kN",
        f"CQC combination of three modal base shears at 5 percent damping (A-883) for the {rec}")
    put("modal.bldg3.base_shear_history", V["modal_vb_th"], "kN",
        f"peak base shear by exact modal superposition of the full histories; same building and record; CQC / history = {V['modal_vb_cqc'] / V['modal_vb_th']:.4f}")
    put("damping.spectrum_exponent_2_to_5", V["dmp_p25"], "1",
        f"exponent p with Sa(2 %)/Sa(5 %) = (5/2)^p, mean over T = 0.2 .. 1.0 s of the same record (A-880, A-883); a property of this record")
    put("ssi.period_ratio_vs400", V["ssi_Tt_400"] / soil["T_fixed_s"], "1",
        f"T~/T of the column-of-soil model for Vs = 400 m/s, rho {soil['rho_kg_m3']:.0f} kg/m3, R {soil['radius_m']:.0f} m, H {soil['depth_m']:.0f} m, fixed-base T {soil['T_fixed_s']} s (all tag c, A-884); concept level")
    put("ssi.zeta_eff_vs400", V["ssi_zeta_400"], "1",
        "damping of the lowest complex mode of the same model with radiation dashpots rho Vs A and rho Vp I (tag c, A-884, A-883); not an impedance-function result")
    put("isrs.top_floor_zpa_over_ground", V["isrs_zpa3"] / c.PGA_G, "1",
        f"peak top-floor acceleration over the {pga}, exact modal superposition at 5 percent structural damping (A-882, A-883)")
    put("isrs.tuned_top_floor_Sa_mean_3pct", V["tuned_mean_03"], "g",
        f"mean over {int(V['tuned_n'])} records of the top-floor spectrum value at mode 1 for 3 percent equipment damping; standard error of the mean {V['tuned_se_03']:.3f} g; records differ only by seed")
    put("anchor.skid.tension_per_far_anchor", V["anc_T_A"], "kN",
        f"model A (rigid plate bearing on the concrete) for a {sk['mass_kg']:.0f} kg skid, h_cg {sk['h_cg_m']} m, anchors {sk['anchor_x_m']} x {sk['anchor_y_m']} m, "
        f"horizontal acceleration {V['anc_zpa2']:.4f} g (floor-2 ZPA of Chapter 45) and vertical {sk['vert_over_horiz']} of it (A-887)")
    put("anchor.skid.shear_per_anchor", V["anc_V"], "kN", "same skid and acceleration; the horizontal force shared by four anchors")
    put("anchor.skid.uplift_onset", V["anc_ah_up"], "g",
        f"horizontal acceleration at which the overturning moment equals the restoring moment, with vertical = {sk['vert_over_horiz']} x horizontal (A-887)")
    put("qual.enveloping_scale", V["qual_sreq"], "1",
        "factor by which a unit-g synthetic table motion (seed 4502, 30 s, A-889) must be scaled for its 5 percent spectrum to envelope the broadened top-floor spectrum at 45 frequencies")
    put("category.median_capacity_over_design_SC_D", V["cat_ratio_D"], "1",
        "10^(1/p) exp(p beta^2/2) with the local slope p of the Chapter 42 hazard curve above 1/2475 per year, beta 0.4 and a failure target of one tenth of the exceedance rate (A-891, A-883); invented category")
    put("combination.directional_rule_over_srss", V["dir_rule"] / V["dir_srss"], "1",
        "1.0/0.4/0.4 combination over SRSS for components 45, 30 and 20 kN (teaching values, A-886)")
    put("loads.gamma_L", V["gL"], "1",
        f"design value over mean of the live load at a reliability index {c.R('loads')['beta_target']} for a member with resistance COV {c.R('loads')['R_cov']} (A-885)")
    return out
# [end: build]


TAGFA = {"a": "الف", "b": "ب", "c": "ج", "m": "م"}


def num(x: float) -> str:
    """Five significant digits, plain."""
    return "$" + format(x, "#.5g").rstrip(".") + "$"


def table(d: dict) -> str:
    rows = ["<!-- GENERATED by companion/ch45/handover.py; do not edit. -->\n\n",
            "| کلید | مقدار | یکا | برچسب |\n|--------------------------------|-----------|------|------|\n"]
    for k, v in d.items():
        rows.append(f"| [{k}]{{.ltr}} | {num(v['value'])} | [{v['unit']}]{{.ltr}} | ({TAGFA[v['tag']]}) |\n")
    return "".join(rows)


if __name__ == "__main__":
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    with open(os.path.join(ROOT, "chapters", "45", "_45-gen-handover.qmd"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write(table(d))
    for k, v in d.items():
        print(f"{k:<40} {v['value']:.5g} {v['unit']}")
