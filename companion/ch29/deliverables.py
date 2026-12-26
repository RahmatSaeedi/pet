"""Chapter 29 hand-over: companion/ch29/expected/handover.json (dotted keys,
six fields: value, unit, note, tag, source, retrieved). Every basis named in
a note is written from the variable that computes the value; the tag is
authored key by key (m computed by this book, c teaching choice)."""
from __future__ import annotations

import json
import os

import l29c as C
import l29d as D
import l29f as F
import l29g as G
import setup29 as s
from c29 import ROOT
from setup29 import Report, m

OUT: dict[str, dict] = {}
RETRIEVED = "2026-12-23"       # one date: the day the inputs were read and run

IAEA = "IAEA recommended cross section"
SRC = "Chapter 29 model (companion/ch29/deliverables.py)"
STOP = "stopping power: NIST PSTAR"
STOPM = "stopping power of the metal: Chapter 28 (Bethe x PSTAR ratio of " \
        "the neighbours in Z)"
S_LIQ = f"{SRC}; O-18(p,n)F-18: {IAEA} (Chapter 3 table); {STOP}"
S_GAS = f"{SRC}; N-14(p,a)C-11: {IAEA} (TECDOC-1211, 2001); {STOP}"
MODEL = "TENDL-2019, a model library (shapes and teaching)"
S_NI = f"{SRC}; Ni-64(p,n): {IAEA}, digitized (Chapter 28); all other " \
       f"nickel channels: {MODEL}; {STOPM}"
S_ZN = f"{SRC}; Zn-68(p,n), Zn-68(p,2n), Zn-67(p,n), Zn-66(p,n): {IAEA}; " \
       f"Zn-67(p,2n): {MODEL}; {STOPM}"
S_Y = f"{SRC}; Y-89(p,n): {IAEA}, digitized (Chapter 28); Y-89(p,2n): " \
      f"{MODEL}; {STOPM}"
S_EL = {"Ni": S_NI, "Zn": S_ZN, "Y": S_Y}
S_TH = f"{SRC}; Chapter 21 correlations, Chapter 13 water isobar; k and " \
       "melting point: Ho, Powell and Liley 1972; geometry: teaching values"
S_COST = f"{SRC}; teaching prices, recovery and process cost (no public " \
         "list price)"
KEY = {"Ni": "Ni64.Cu64", "Zn": "Zn68.Ga68", "Y": "Y89.Zr89"}
SHORT = {"Ni": "Ni64", "Zn": "Zn68", "Y": "Y89", "O18": "O18"}


def put(key, value, unit, note, tag, source) -> None:
    assert tag in ("a", "b", "c", "m") and note.strip() and source.strip(), key
    OUT[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                "source": source, "retrieved": RETRIEVED}


def liquid_gas() -> None:
    q = C.liquid()
    et, t = q["E water"], s.IRR["f18"]
    put("target.class_count", 3, "-", "liquid, gas, solid: the classes this "
        "chapter uses; a choice of the book, not a count", "c", SRC)
    band = f"{et:.2f} -> {s.E_LOW_W:g} MeV"
    put("liquid.F18.energy_at_water", et, "MeV",
        f"{s.N_FOIL:g} Havar foils of {s.FOIL_UM:g} um from {s.E0:g} MeV, "
        "stopping table of copper as stand-in for Havar", "m", S_LIQ)
    put("liquid.F18.per_proton", q["Y"], "1/proton",
        f"{band}, enrichment {s.TH_O18:g} already contained", "m", S_LIQ)
    put("liquid.F18.saturation_per_uA", q["sat GBq/uA"], "GBq/uA",
        f"{band}, enrichment {s.TH_O18:g} already contained", "m", S_LIQ)
    put("liquid.F18.EOB_per_uA", q["EOB/uA"], "GBq/uA",
        f"end of bombardment after {t:g} h, {band}; Chapter 31 multiplies "
        "it by a dual-target current", "m", S_LIQ)
    put("liquid.F18.current_for_one_batch", q["I for 31.4 GBq"], "uA",
        f"for 31.4 GBq at end of bombardment in {t:g} h: the one-batch plan "
        "of Chapter 1, which the campus did NOT choose; kept as an exercise "
        "value and for its readers", "m", S_LIQ)
    put("liquid.F18.EOB_at_run", q["EOB 50 uA"], "GBq",
        f"one target, {s.I_F18:g} uA, {t:g} h, {band}", "m", S_LIQ)
    put("liquid.F18.beam_power", s.I_F18 * et, "W",
        f"{s.I_F18:g} uA x {et:.2f} MeV, all of it left in the water", "m",
        S_LIQ)
    g = C.gas()
    gc = s.GC
    base = (f"N2, {gc['fill_bar']:g} bar at {gc['t_cold_K']:g} K, "
            f"{gc['length_cm']:g} cm, entry {et:.2f} MeV")
    hot = base + (f"; the gas in the beam at {gc['t_hot_K']:g} K (teaching "
                  "value) and the pressure unchanged: a lower bound for the "
                  "density in a closed chamber")
    put("gas.C11.per_proton_full_stop", g["Y full"], "1/proton",
        f"N2 thick enough to stop the beam, {et:.2f} -> 4 MeV (first energy "
        "of the table)", "m", S_GAS)
    put("gas.C11.density_reduction_at_hot", g["density factor"], "-", hot,
        "m", S_GAS)
    put("gas.C11.exit_energy_hot", g["E out hot"], "MeV", hot, "m", S_GAS)
    put("gas.C11.per_proton_hot", g["Y hot"], "1/proton", hot, "m", S_GAS)


def solid() -> None:
    wr = s.RULE
    for el in ("Ni", "Zn", "Y"):
        x, k, src = D.case(el), KEY[el], S_EL[el]
        ei, eo = x["w"]
        band = f"{ei:g} -> {eo:g} MeV"
        put(f"window.{k}.E_in", ei, "MeV",
            f"highest energy, rounded down to 0.1, with sigma(p,2n)/sigma"
            f"(p,n) <= {wr['m_max']:g} (teaching rule)", "m", src)
        put(f"window.{k}.E_out", eo, "MeV",
            f"keeps {wr['tail_yield']:g} of the yield from {ei:g} MeV to the "
            "threshold (teaching rule), rounded to 0.1", "m", src)
        put(f"yield.{k}.per_proton", x["Y"], "1/proton",
            f"band {band}, enrichment already contained", "m", src)
        put(f"yield.{k}.saturation_per_uA", m.sat_per_uA(x["Y"]), "GBq/uA",
            f"band {band}, enrichment already contained", "m", src)
        put(f"yield.{k}.EOB_at_run", x["EOB"], "GBq",
            f"{s.I_SOLID:g} uA, {s.IRR_H[el]:g} h; energy band "
            f"{ei:g}->{eo:g} MeV", "m", src)
        t = G.target_mass_mg(el)
        f = f"; enriched metal, {t['factor']:.4f} x the natural mass for the " \
            "same atoms per cm2" if el != "Y" else ""
        put(f"mass.{k}.mass_thickness", t["rt"], "mg/cm2",
            f"along the beam, band {band}{f}", "m", src)
        put(f"mass.{k}.plated", t["plated"], "mg",
            f"spot of {s.SPOT_MM:g} mm x area margin "
            f"{s.REC['plating_area_margin']:g}, band {band}{f}", "m", src)


def purity() -> None:
    def run(el, x):
        return (f"{s.I_SOLID:g} uA, {s.IRR_H[el]:g} h, {s.WAIT_H[el]:g} h "
                f"after end of bombardment, band {x['w'][0]:g} -> "
                f"{x['w'][1]:g} MeV")
    ni, zn, y = D.case("Ni"), D.case("Zn"), D.case("Y")
    mix = "; product on an IAEA curve, impurities on a model library"
    put("purity.Cu64.element", ni["el"], "-",
        "activity share among copper isotopes; " + run("Ni", ni) + mix, "m",
        S_NI)
    put("purity.Cu64.all", ni["all"], "-",
        "activity share among all radionuclides made in the nickel; "
        + run("Ni", ni) + mix, "m", S_NI)
    put("impurity.Cu63_per_Cu64_atoms", ni["rates"]["Cu-63"] / ni["Y"], "-",
        "stable Cu-63 atoms made per Cu-64 atom made; band "
        f"{ni['w'][0]:g} -> {ni['w'][1]:g} MeV" + mix, "m", S_NI)
    put("purity.Ga68.element", zn["el"], "-",
        "activity share among gallium isotopes; " + run("Zn", zn), "m", S_ZN)
    for n in ("66", "67"):
        put(f"impurity.Ga{n}_per_Ga68", zn["R"]["Ga-" + n], "-",
            "activity ratio; " + run("Zn", zn), "m", S_ZN)
    z3 = D.case("Zn", s.CH3W["Zn"])
    put("impurity.Ga67_per_Ga68_ch3_window", z3["R"]["Ga-67"], "-",
        "activity ratio; " + run("Zn", z3), "m", S_ZN)
    put("impurity.Zr88_per_Zr89", y["R"]["Zr-88"], "-",
        "activity ratio; " + run("Y", y) + mix, "m", S_Y)


def heat() -> None:
    z = F.zn_case()
    a, b = F.chain(z), F.chain(z, whole_beam=False)
    ii = (f"{z['i']:g} uA on Zn-68, {z['ei']:g} -> {z['eo']:g} MeV, spot "
          f"{s.SPOT_MM:g} mm, {s.GEO['grazing_deg']:g} deg to the beam")
    pk = f"axis of a Gaussian spot, {s.FB:g} x the mean"
    one = "; one-dimensional chain, an UPPER bound for this temperature"
    lay = "; heat of the layer only: NOT the reference, use the key without " \
          "_layer_only; " + ii
    put("thermal.Zn.beam_power", z["P"], "W",
        "left in the zinc layer; " + ii, "m", S_TH)
    put("thermal.Zn.beam_power_total", z["P_tot"], "W",
        "carried by the beam at the layer; " + ii, "m", S_TH)
    put("thermal.Zn.peak_flux", z["q_peak"] / 1e3, "kW/m2",
        f"layer heat, {pk}; {ii}", "m", S_TH)
    put("thermal.Zn.peak_flux_whole_beam", z["q_tot_peak"] / 1e3, "kW/m2",
        f"whole beam, {pk}; {ii}", "m", S_TH)
    put("thermal.Zn.h_water", z["h"], "W/(m2 K)",
        f"Chapter 21 rule at Re {z['w']['Re']:.0f}, channel "
        f"{s.GEO['channel_gap_mm']:g} x {s.GEO['channel_width_mm']:g} mm, "
        f"{s.GEO['channel_v_m_s']:g} m/s, water properties at "
        f"{F.T_PROP:g} C", "m", S_TH)
    put("thermal.Zn.surface_temperature", a["ts"], "C",
        f"REFERENCE: whole beam to the water; {ii}{one}", "m", S_TH)
    put("thermal.Zn.boiling_flux_ratio", a["onb_ratio"], "-",
        "REFERENCE: flux at the onset of boiling (Bergles-Rohsenow, "
        f"{s.GEO['loop_bar']:g} bar) over the whole-beam axis flux; {ii}",
        "m", S_TH)
    put("thermal.Zn.melting_margin_ratio", a["melt_ratio"], "-",
        "REFERENCE: (melting point - water) / (surface - water); not a "
        f"statement of adequacy; {ii}{one}", "m", S_TH)
    put("thermal.Zn.boiling_onset_current", a["i_onb"], "uA",
        f"current at which that ratio is 1; same geometry; {ii}", "m", S_TH)
    past = (a["i_melt"] / a["i_onb"] - 1) * 100
    put("thermal.Zn.melting_current_bound", a["i_melt"], "uA",
        f"straight line drawn {past:.1f} % past the onset of boiling, where "
        f"the single-phase chain no longer holds: a number to compare, not "
        f"a current; {ii}", "m", S_TH)
    put("thermal.Zn.surface_temperature_layer_only", b["ts"], "C",
        "teaching step" + lay, "m", S_TH)
    put("thermal.Zn.boiling_flux_ratio_layer_only", b["onb_ratio"], "-",
        "teaching step" + lay, "m", S_TH)
    put("thermal.Zn.melting_margin_ratio_layer_only", b["melt_ratio"], "-",
        "teaching step" + lay, "m", S_TH)


def money() -> None:
    for el in ("Ni", "Zn", "Y", "O18"):
        c = G.cost(el)
        n = (f"{c['mass']:.1f} mg at {c['price']:g} EUR/mg (teaching price, "
             "2026)")
        w = f"; recovery {c['r']:g} at {c['proc']:g} EUR per batch"
        k = SHORT[el]
        put(f"cost.{k}.per_batch_no_recovery", c["no_recovery"], "EUR", n,
            "m", S_COST)
        put(f"cost.{k}.per_batch_with_recovery", c["with"], "EUR", n + w,
            "m", S_COST)
        if el != "O18":
            put(f"cost.{k}.break_even_recovery", c["r_star"], "-",
                n + w + "; above 1: recovery never pays at this price", "m",
                S_COST)


def activation() -> None:
    a = G.activation()
    src = f"{SRC}; cross sections: {MODEL}; Havar shares: vendor page " \
          "(Co, Cr and Ni only)"
    foil = (f"first Havar foil, {s.FOIL_UM:g} um, {s.E0:g} -> "
            f"{a['E out']:.2f} MeV")
    year = (f"{foil}; after one year of {a['uAh per year']:g} uA h, taken as "
            f"a steady mean current of {a['mean current uA']:.2f} uA")
    note = {"Co-58": "from cobalt (Co-59)",
            "Co-57": "from nickel (Ni-58, Ni-60; the Ni-57 made is counted "
                     "as Co-57) and cobalt; iron and tungsten not counted"}
    for p, t in note.items():
        k = f"activation.Havar.{p.replace('-', '')}"
        put(k + "_per_proton", a["Y " + p], "1/proton", f"{foil}; {t}", "m",
            src)
        put(k + "_after_year", a[f"MBq {p} 1 y"], "MBq", f"{year}; {t}",
            "m", src)


def build() -> dict:
    OUT.clear()
    liquid_gas()
    solid()
    purity()
    heat()
    money()
    activation()
    return OUT


if __name__ == "__main__":
    build()
    old = json.load(open(os.path.join(ROOT, "companion", "ch29", "expected",
                                      "handover.json"), encoding="utf-8"))
    assert set(old) <= set(OUT), set(old) - set(OUT)   # no key is lost
    with open(os.path.join(ROOT, "companion", "ch29", "expected",
                           "handover.json"), "w", encoding="utf-8",
              newline="\n") as fh:
        json.dump(OUT, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    r = Report()
    for k, v in OUT.items():
        r.kv(k, v["value"], ".5g", v["unit"], width=48)
    r.save("companion/ch29/expected/handover.txt")
