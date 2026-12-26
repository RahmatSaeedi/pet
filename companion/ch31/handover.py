"""Chapter 31 hand-over (D-929 schema): every key carries
{value, unit, note, tag, source, retrieved}; note, source, retrieved non-empty.

KEY NAMES carry only the parameters that DEFINE a quantity (a position, a
resistivity target, an L/D, a scenario word), never a value this chapter
computed (D-921). The BASIS of each key is stated in its note:

  naa.*      per the comparator Au-198 (411.8 keV) and the stated gamma line;
             Hogdahl (f, Q0) quantities are on the phi_th = n_th v0 basis,
             Westcott quantities (g, s0, r) on the phi_W = n v0 basis
  ntd.*      per cm3 of natural silicon at 2.33 g/cm3, n-type, fully ionised,
             thermal-equivalent fluence = phi_th t, epithermal share separate
  radiography.*  phi_th at the inlet is Chapter 26's graphite-row value
  alloc.*    one position = one position of the graphite row for ONE reactor
             cycle (40.14 full-power days); values are in the decision owner's
             relative units, scenario 'baseline' is printed in the table

Chapter 26 keys read by name (through common.py): position.graphite_row.*,
position.in-core_fuel_avg.*, position.flux_trap_average.*,
position.pneumatic_tube.*, capacity.*, demand.* (Ch 5 basis only).
Writes expected/handover.json and .txt and chapters/31/_31-gen-handover.qmd.
Use:  import handover; handover.load()["ntd.epi_factor.graphite_row"]
"""
from __future__ import annotations

import json
import math
import os

import common as c
from common import data, load as load_chapter, m
from homayoun.report import ROOT
import l_c_k0
import l_d_doping as d
import l_e_image as e
import l_g_alloc as g

JSON = os.path.join(ROOT, "companion", "ch31", "expected", "handover.json")
RETRIEVED = "2026-12-02"
m6 = load_chapter(6, "model")
inp6 = load_chapter(6, "inputs")
lc6 = load_chapter(6, "lesson_conventions")


# [start: build]
def build() -> dict:
    out = {}

    def put(key, value, unit, note, tag="m", source="Chapter 31 model"):
        assert note and source and RETRIEVED
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": RETRIEVED}

    ev = "built from evaluated data (data/nuclear*.yml, ENSDF, Atlas via Ch 6, CIAAW)"
    # ---------------- NAA
    for p in ("Co-60", "Mn-56", "Mo-99", "Zn-65"):
        a = c.analyte(p)
        put(f"naa.k0_Au.{p}", c.k0(p), "-",
            f"k0 relative to Au-198 (411.8 keV), analyte line {a['E']:g} keV; "
            "k0 = M_Au th_x gamma_x s0_x / (M_x th_Au gamma_Au s0_Au); "
            "no g, no f, no alpha: a data ratio, independent of position; sigma0 from the "
            "LIBRARY evaluation (Atlas 2006 via Pritychenko and Mughabghab 2012, e.g. Au "
            "98.65 b, Co 37.18 b), NOT the resonance-rebuilt sigma0 of Ch 6 rates() "
            "(Au 98.607 b, Co 37.099 b); computed by this book (tag m); inputs M, theta, "
            "gamma, sigma0 all tag a; not compared with the IUPAC "
            "k0 tabulation (open item)", "m", ev)
    for t in ("Au-197", "Co-59", "Mn-55", "Mo-98", "Zn-64"):
        put(f"naa.Q0.{t}", m.q0_of(c.xs(t, "sigma_g"), c.xs(t, "I_g")), "-",
            "Q0 = I0/sigma0 at alpha = 0, E_Cd = 0.5 eV; Hogdahl convention "
            "(phi_th = n_th v0 sub-cadmium); I0 includes the 1/v tail; library values "
            "(not resonance-rebuilt); a selection inside one evaluated compilation, not computed here", "a",
            "Ch 6 data: Atlas 2006 via Pritychenko and Mughabghab 2012")
    t_k = inp6.reg("hrr.inlet_temperature") + 273.15
    pos6 = inp6.position("in-core")
    au = lc6.rates("Au-197", pos6, t_k)
    co = lc6.rates("Co-59", pos6, t_k)
    pa, pc = c.analyte("Au-198"), c.analyte("Co-60")
    na = data.constant("NA_per_mol")
    asp = lambda a, r: na * a["th"] * a["gam"] / a["M"] * r
    true_ratio = asp(pc, co["direct"]) / asp(pa, au["direct"])
    q_au = m.q0_of(pa["s0"], pa["i0"])
    q_co = m.q0_of(pc["s0"], pc["i0"])
    w_h = m.conc_k0(true_ratio, 1.0, c.k0("Co-60"), pos6["f"], q_au, q_co)
    w_w = true_ratio / (asp(pc, co["west"]) / asp(pa, au["west"]))
    src = "Ch 6 direct integral over the composite spectrum vs the k0 formula"
    put("naa.bias_Co_over_Au.in-core.hogdahl", w_h - 1.0, "fraction",
        "(w_est/w_true - 1), base: the true mass-fraction ratio; Hogdahl k0 route "
        f"with the LIBRARY data set (library k0 and library Q0) and nominal f = "
        f"{pos6['f']:g} (phi_th = n_th v0), alpha = 0; truth = direct integral of the "
        "Chapter 6 in-core spectrum, built from the resonance-REBUILT cross sections, "
        "so the library set carries a data offset (about 1.1 percentage points against "
        "the rebuilt set); computed (tag m); inputs: k0 and Q0 tag a, f tag c, "
        "composite spectrum of Ch 6 tag c", "m", src)
    k0_re = c.k0("Co-60") * (co["s0"] / au["s0"]) / (pc["s0"] / pa["s0"])
    w_hr = m.conc_k0(true_ratio, 1.0, k0_re, pos6["f"], au["i0"] / au["s0"],
                     co["i0"] / co["s0"])
    put("naa.bias_Co_over_Au.in-core.hogdahl_rebuilt", w_hr - 1.0, "fraction",
        "(w_est/w_true - 1), base: the true mass-fraction ratio; Hogdahl k0 route "
        f"with the REBUILT data set (k0 = {k0_re:.5f} from the rebuilt sigma0, rebuilt "
        f"Q0) and nominal f = {pos6['f']:g}; the same data set as the truth, so the "
        "difference to the Westcott key is physics (flux convention), not data; "
        "computed (tag m); inputs: rebuilt cross sections tag a, f tag c, composite "
        "spectrum of Ch 6 tag c", "m", src)
    put("naa.bias_Co_over_Au.in-core.westcott", w_w - 1.0, "fraction",
        "(w_est/w_true - 1), base: the true mass-fraction ratio; Westcott route "
        "(g, s0, r; phi_W = n v0) on the resonance-REBUILT data set (its k0 is "
        f"{k0_re:.5f}, not the library {c.k0('Co-60'):.5f}), same truth; computed "
        "(tag m); inputs: rebuilt cross sections tag a, composite spectrum of Ch 6 tag c", "m", src)
    # ---------------- NTD
    s = d.silicon()
    r = s["r"]
    pos = c.position(r["position"])
    n_p = d.needed_n(r["rho_target_ohm_cm"], r["mobility_cm2_per_Vs"], s["e"])
    epi = 1 + s["q0"] / pos["f"]
    t_irr = n_p / (s["n30"] * s["s0"] * m.BARN * pos["phi_th"] * epi)
    lam = s["lam31"]
    put("ntd.N30_per_cm3", s["n30"], "cm-3",
        "Si-30 atoms per cm3 of natural silicon, density 2.33 g/cm3 (NIST), Si-30 "
        "atom fraction 3.0735 % (ENSDF; CIAAW interval 3.037 to 3.110 %); computed "
        "from evaluated data (tag m); inputs density, abundance, atomic weight all tag a", "m",
        "NIST density; ENSDF abundance via LiveChart; CIAAW atomic weight")
    put("ntd.P31_per_cm3_per_thermal_fluence", s["n30"] * s["s0"] * m.BARN, "cm-3 per (n cm-2)",
        "phosphorus atoms per cm3 per unit thermal fluence phi_th t (n_th v0 basis), "
        "thermal capture only: N30 sigma0, per cm3 of natural silicon at 2.33 g/cm3 "
        "(Si, not SiO2); multiply by the epithermal factor 1 + Q0/f of the position; "
        "no burn-up, no P-31 capture; computed (tag m); inputs N30 and sigma0 tag a",
        "m", ev)
    put("ntd.thermal_fluence.rho_100_ohm_cm.thermal_only",
        d.thermal_fluence(n_p, s["n30"], s["s0"], 1.0), "n cm-2",
        "thermal fluence phi_th t for 100 ohm cm n-type, thermal capture only (epithermal "
        "factor 1); electron mobility 1350 cm2/(V s) is a teaching value; computed (tag m); inputs: sigma0 "
        "and N30 tag a, mobility and target resistivity tag c", "m",
        "Chapter 31 model; mobility tag c (open item)")
    put("ntd.epi_factor.graphite_row", epi, "-",
        f"1 + Q0/f of Si-30 at the Chapter 26 graphite-row position (f = {pos['f']:g}), "
        "g = 1; multiplies the thermal production rate; Hogdahl convention; "
        "computed (tag m): Q0 = 1.11 tag a (measured, k0 data base; not the Atlas 5.89), f tag c (Ch 6 teaching value A-100 read through the "
        "Ch 26 key)", "m",
        "Ch 6 teaching f via Ch 26 position key")
    put("ntd.t_irr_h.rho_100_ohm_cm.graphite_row", t_irr / 3600.0, "h",
        "irradiation time to 100 ohm cm at the Chapter 26 graphite-row phi_th, epithermal "
        "part included; time at flux, excludes loading and wait; computed (tag m); inputs: "
        "phi_th and f tag c (Ch 26 key), sigma0 and N30 tag a, mobility and target "
        "resistivity tag c", "m", "Chapter 31 model")
    put("ntd.Si31_over_final_P_at_EOB.rho_100_ohm_cm.graphite_row",
        m.si31_fraction_at_eob(lam, t_irr), "-",
        "Si-31 atoms at end of irradiation over the phosphorus that exists after full decay "
        "(base: final phosphorus); (1 - e^{-lam t})/(lam t); computed (tag m); inputs: lam tag a (ENSDF), t_irr tag m", "m",
        "Chapter 31 model")
    put("ntd.wait_h.rho_100_ohm_cm.graphite_row.residual_1em3",
        m.wait_for_residual(lam, t_irr, r["wait_residual_fraction"]) / 3600.0, "h",
        "waiting after end of irradiation until the Si-31 left is 0.001 of the final "
        "phosphorus (base: final phosphorus); computed (tag m); inputs: lam tag a, residual "
        "fraction 0.001 tag c, t_irr tag m", "m", "Chapter 31 model")
    l_dif = d.si_diffusion(s)["l_dif"]          # single owner (D-013)
    put("ntd.diffusion_length_Si_cm", l_dif, "cm",
        "L = sqrt(D/Sigma_a) of silicon for the n v0 balance: D = (vbar/v0)/(3 Sigma_tr), "
        "Sigma_a at 2200 m/s, mean cosine 2/(3A); natural Si at 2.33 g/cm3, inlet T; "
        "computed (tag m); inputs: Sears cross sections and density tag a, inlet T tag b",
        "m", "Sears 1992 via Ch 6 + Chapter 31 model")
    put("ntd.axis_over_surface.diameter_15_cm", m.ingot_axis_over_surface(7.5, l_dif),
        "-", "thermal flux on the axis over the flux at the surface of a 15 cm ingot "
        "(infinite length, surface flux fixed; base: surface flux); scattering of POWDER "
        "silicon, so an upper estimate of the dip: a single crystal scatters less and "
        "IAEA-TECDOC-1681 gives under 2 % for this diameter; computed (tag m); "
        "inputs: L_dif tag m, ingot radius 7.5 cm tag c", "m", "Chapter 31 model")
    h_e = data.reg("hrr.active_height") / 10.0 + 2 * data.reg("hrr.axial_reflector_savings_cm")
    put("ntd.end_over_centre.length_40_cm", math.cos(math.pi * 20.0 / h_e), "-",
        "cos(pi (l/2)/H_e) with H_e = 60 + 2 x 8 cm (Chapter 10); end flux over centre "
        "flux of a 40 cm ingot centred on the midplane (base: centre); computed (tag m); "
        "inputs: active height and savings tag b (ANL/TECDOC-233), ingot length 40 cm tag c", "m",
        "Chapter 10 benchmark values + Chapter 31 model")
    x = math.pi * 20.0 / h_e
    put("ntd.mean_over_centre.length_40_cm", math.sin(x) / x, "-",
        "mean flux over a 40 cm ingot centred on the midplane over the centre flux, same assumed "
        "cosine as ntd.end_over_centre; sin(x)/x, x = pi l/(2 H_e); computed (tag m); inputs: "
        "active height and savings tag b, ingot length tag c", "m",
        "Chapter 10 benchmark values + Chapter 31 model")
    put("ntd.Q0.Si-30", s["q0"], "-",
        "Q0 = I0/sigma0 of Si-30 measured in reactors, alpha = 0, E_Cd = 0.55 eV of the k0 "
        "convention; used by every ntd.* and alloc.* key of this chapter; the Atlas 2006 prints "
        "I0 = 0.63 b (Q0 5.89), which needs one more strong resonance; n_TOF does not see the one that JENDL-5 has at 2.35 keV", "a",
        "k0 Nuclear Data Sub-Committee data base, 2019-04-04 (file opened 2026-12-23)")
    # ---------------- radiography and beam
    rr = c.reg("radiography")
    posr = c.position(rr["position"])
    put("radiography.image_over_inlet.LD_100", m.inlet_to_image(100.0), "-",
        "phi_image/phi_inlet = 1/(16 (L/D)^2), circular aperture, uniform isotropic inlet, "
        "L >> D; computed (tag m); input: L/D = 100 tag c", "m", "Chapter 31 derivation (solid angle)")
    put("radiography.phi_image.LD_100.graphite_row", posr["phi_th"] * m.inlet_to_image(100.0),
        "n cm-2 s-1", "phi_th (n_th v0) of the graphite row times 1/(16 (L/D)^2); a geometric REFERENCE "
        "value, neither ceiling nor floor (the geometric term is known: +1 % at L/D = 5; "
        "forward anisotropy of the inlet raises the coefficient and wall loss lowers it, "
        "both unmeasured; no scatter, no filter loss); computed (tag m); inputs: inlet phi_th tag c (Ch 26 key), L/D = 100 tag c", "m",
        "Ch 26 position key + Chapter 31 model")
    put("radiography.unsharpness_mm.LD_100.gap_2_cm", m.unsharpness(rr["gap_cm"], 100.0) * 10,
        "mm", "geometric unsharpness U_g = l/(L/D) for sample-to-detector distance 2 cm; computed (tag m); inputs: gap 2 cm and "
        "L/D = 100 tag c", "m",
        "Chapter 31 model")
    bi = data.nuclear()["beam_materials"]["Bi"]
    rho = bi["density_g_cm3"]["value"]
    n_bi = rho * data.constant("NA_per_mol") / c.aw("Bi")
    sa_bi = n_bi * bi["sigma_a_b"]["value"] * m.BARN
    put("beam.Bi_filter.thermal_transmission_best.10_cm", math.exp(-sa_bi * 10.0), "-",
        "best case for a single crystal: absorption only, coherent scattering ignored (the "
        "polycrystal worst case is 0.076); base: unfiltered beam; inputs NIST sigma_a and "
        "density tag a; computed (tag m) under an idealised single-crystal model", "m",
        "NIST NCNR n-lengths (Sears 1992), NIST density")
    mu1 = bi["mu_rho_cm2_g"]["values"][0] * rho
    put("beam.Bi_filter.gamma_transmission.1_MeV.10_cm", math.exp(-mu1 * 10.0), "-",
        "narrow-beam attenuation of 1 MeV photons, no build-up (optimistic); base: "
        "unfiltered photon beam; computed (tag m); input NIST mu/rho and density tag a, "
        "filter length 10 cm tag c; optimistic model", "m",
        "NIST XrayMassCoef Z = 83 + Chapter 31 model")
    # ---------------- allocation (scenario 'baseline')
    a = c.reg("allocation")
    y, val, cap, p_av, dn, da = g.build(a, s, c.position("graphite_row"))
    res = g.solve_lp(val, cap, p_av)
    vx = []
    for nb in (0, 1, 2):
        rr_ = g.solve_lp(val, cap, p_av, fixed_beam=nb)
        vx.append(-rr_.fun - nb * val["beam"])
    sc = "scenario baseline: register ch31.allocation (weights are the decision owner's, not prices)"
    put("alloc.per_position_cycle.NTD_kg.rho_30_ohm_cm.graphite_row", y["kg"], "kg",
        "silicon one graphite-row position can irradiate in one cycle at the mean target "
        "30 ohm cm, mid-place flux used for the whole ingot and every ingot counted, also those whose ends would fail a wish of uniformity (mean flux: ntd.mean_over_centre), 16.5 kg ingots of undoped natural-isotope monocrystalline silicon (Si, not SiO2), 1 h turnaround; phi_th of the Ch 26 key; same number as alloc.break_even_weight.beam_tube_2 "
        "but a different quantity (kg here, value units there), equal only while the NTD weight is 1 per kg; computed (tag m); inputs: phi_th and f tag c "
        "(Ch 26 key), cycle length computed by Ch 14 from tag b ANL inputs (tag m), target "
        "resistivity, mobility, ingot mass and turnaround tag c", "m",
        "Chapter 31 model on Ch 26 position")
    put("alloc.per_position_cycle.NAA_batches.graphite_row", y["batches"], "batches",
        "6 h irradiation + 1 h turnaround per long NAA batch in one graphite-row position "
        "over one 40.14 d cycle; one batch = one occupancy of the position by an NAA load "
        "(the number of samples per batch is not modelled, so the key cannot be converted "
        "to samples); computed (tag m); inputs: 6 h and 1 h tag c, cycle length tag m", "m",
        "Chapter 31 model on Ch 26 position")
    put("alloc.trap_share_used_by_isotopes.ch5_demand_basis",
        sum(c.trap_row(i)["share"] for i in ("Lu-177", "I-131", "Cu-64")), "fraction",
        "sum of Chapter 26 demand.*.share_of_trap for Lu-177, I-131 and Cu-64 on the Ch 5 "
        "dose basis (NOT the Ch 25 weekly exercise inputs); each share is measured against "
        "the trap capacity for THAT isotope alone (Ch 26: all capsules of one cycle with "
        "the whole trap given to it), so the shares are fractions of one shared resource "
        "and add, provided the trap sites are divisible and interchangeable and mixing "
        "the three schedules is free; computed (tag m); inputs: the three Ch 26 share_of_trap "
        "keys, each as tagged in Chapter 26", "m", "Ch 26 hand-over, read by name")
    put("alloc.shadow_price.position_cycle.baseline", -res.ineqlin.marginals[0], "value units",
        "value per position at the LP optimum with a fractional number of tubes; at this optimum the beam tube is the marginal user, so the "
        "value equals the beam weight exactly (an input reappearing, not an independent result); "
        "if the beam weight changes it follows one-for-one until another user becomes marginal; "
        "computed (tag m); inputs: weights tag c; " + sc, "m",
        "Chapter 31 model (scipy HiGHS)")
    put("alloc.break_even_weight.beam_tube_1.baseline", vx[0] - vx[1], "value units",
        "beam weight per position-cycle above which the FIRST tube beats none; computed (tag m); inputs: weights tag c; " + sc, "m",
        "Chapter 31 model")
    put("alloc.break_even_weight.beam_tube_2.baseline", vx[1] - vx[2], "value units",
        "beam weight per position-cycle above which the SECOND tube beats one; numerically equal to alloc.per_position_cycle.NTD_kg only because the NTD "
        "weight is exactly 1 value unit per kg (different quantity, different unit; the "
        "equality breaks when that weight is not 1); computed (tag m); inputs: weights tag c; " + sc, "m",
        "Chapter 31 model")
    return out
# [end: build]


def fmt(v):
    return f"{v:.4g}" if abs(v) >= 1e-3 and abs(v) < 1e6 else f"{v:.3e}"


def brk(s):
    """Allow a line break after . and _ in a long key (zero-width space)."""
    z = chr(0x200B)
    s = s.replace("*", "")
    return s.replace(".", "." + z).replace("_", "_" + z)


def write_table(dct):
    nl = chr(10)
    rows = ["| کلید | مقدار | یکا | برچسب |",
            "|:----------------------------|-------:|:------|:--:|"]
    tag = {"a": "(الف)", "b": "(ب)", "c": "(ج)", "m": "(م)"}
    for k, v in dct.items():
        rows.append(f"| [{brk(k)}]{{.ltr}} | [{fmt(v['value'])}]{{.ltr}} | [{v['unit']}]{{.ltr}} "
                    f"| {tag[v['tag']]} |")
    n_tag = {t: sum(1 for v in dct.values() if v["tag"] == t) for t in "abcm"}
    txt = ("<!-- GENERATED by companion/ch31/handover.py; do not edit. -->" + nl + nl
           + nl.join(rows) + nl + nl
           + ": جدول تحویل فصل ۳۱: "
           f"{n_tag['a']} کلید داده ارزیابی‌شده (الف) و {n_tag['m']} کلید محاسبه‌شده (م). "
           "نتیجه آموزشی — مقدار طراحی نیست. "
           "{#tbl-ch31-handover}" + nl)
    with open(os.path.join(ROOT, "chapters", "31", "_31-gen-handover.qmd"), "w",
              encoding="utf-8", newline=nl) as fh:
        fh.write(txt)


def load_json() -> dict:
    with open(JSON, encoding="utf-8") as fh:
        return json.load(fh)


load = load_json  # noqa: F811  (handover.load() as in the other chapters)


def main():
    dct = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(dct, fh, indent=1, ensure_ascii=False)
    write_table(dct)
    lines = [f"{k:62s} {v['value']:11.5g} {v['unit']}" for k, v in dct.items()]
    with open(JSON.replace(".json", ".txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
