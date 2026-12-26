r"""Chapter 49 hand-over (read by name).

Every key carries value, unit, note, tag, source and retrieved (D-929).  The tag is AUTHORED
per value (D-932a): each result below is this book's own arithmetic on teaching inputs
(register ch49, A-960 ... A-969, tag c) and on inputs read by name from Chapter 48 and the
water table, so it is `m` (D-936); the note names the tag of every input.  Notes are
GENERATED from the same variables that compute the values (D-929b).  These are teaching
results of teaching models: not design values, not setpoints, not limits, not adequacy claims.
No threshold, counting limit or treatment concentration of any regulation appears."""
from __future__ import annotations

import contextlib
import io
import json
import os

import common as c
import s49_c
import s49_d
import s49_e
import s49_f
import s49_g
import s49_h

JSON = os.path.join(c.ROOT, "companion", "ch49", "expected", "handover.json")
SRC = "Chapter 49 teaching models (register ch49, A-960 ... A-969; inputs read by name from Chapter 48)"


def _q(fn):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn()


# [start: build]
def build() -> dict:
    bal, psy = _q(s49_c.balance), _q(s49_c.psychro)
    mer, siz, cst = _q(s49_d.merkel), _q(s49_d.sizing), _q(s49_d.cost)
    cli, fan = _q(s49_e.climate), _q(s49_e.fan)
    dry, cmp_ = _q(s49_f.dry), _q(s49_f.compare)
    wat, cyc, scl = _q(s49_g.water), _q(s49_g.cycles), _q(s49_g.scale)
    drf, wsh = _q(s49_h.drift), _q(s49_h.washout)
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note,
                    "tag": "m", "source": SRC, "retrieved": c.RETRIEVED}

    site = (f"design wet-bulb {c.TWB:.1f} C and dry-bulb {c.TDB:.1f} C are a teaching assumption "
            "(tag c, A-960): the book holds no site climate")
    put("balance.heat_to_reject", bal["P"], "W",
        "loop mass flow x c_p x loop temperature rise, the first two read by name from the Chapter 48 hand-over "
        "(tag m), c_p from the NIST water table (tag a); it reproduces the 10 MW benchmark power (tag b)")
    put("secondary.range", bal["dT_sec"], "K",
        f"duty over (m cp) of the secondary stream: {c.Q_SEC_M3H:.0f} m3/h and the {c.T_SEC_IN:.0f} C inlet are the Chapter 48 "
        "hx_secondary values (tag c, A-941); the range is set by duty and flow, never by climate")
    put("secondary.hot_water_temperature", bal["Th"], "degC",
        f"cold water {c.T_SEC_IN:.1f} C (Chapter 48, tag c) plus the range")
    put("air.design_inlet_enthalpy", mer["h_in"], "J/kg",
        f"enthalpy per kg of dry air at the design pair; {site}")
    put("tower.merkel_number_design", siz["c_fill"], "1",
        f"KaV/L at L/G = 1 that delivers {c.T_SEC_IN:.0f} C at the design wet-bulb, four-point or 200-panel quadrature "
        f"of the Merkel integral; {site}")
    put("tower.approach_design", siz["approach_design"], "K",
        f"cold water {c.T_SEC_IN:.1f} C minus the design wet-bulb {c.TWB:.1f} C (tag c); {site}")
    put("tower.air_mass_flow_design", siz["G"], "kg/s",
        f"secondary mass flow over L/G = {c.FILL['LG_design']:.1f} (tag c, A-962)")
    put("tower.max_liquid_to_gas_ratio", mer["LGmax"], "1",
        f"largest L/G before the air line touches the saturation curve, at the design pair; {site}")
    put("tower.fan_power_design", fan["P0"], "W",
        f"air flow x pressure drop / (density x efficiency) with the assumed {c.FILL['dp_air_design_Pa']:.0f} Pa and "
        f"{c.FILL['fan_efficiency']:.2f} (tag c, A-962); a teaching result, not a fan rating")
    top = cli["rows"][7]
    put("climate.cold_water_at_wetbulb_band_top", top[2], "degC",
        f"fixed tower sized at the design wet-bulb, wet-bulb {top[0]:.0f} C (top of the assumed band, tag c, A-960), "
        "range unchanged")
    put("climate.cold_water_sensitivity_to_wetbulb", cli["slope"], "K/K",
        f"central difference at the design wet-bulb {c.TWB:.1f} C (tag c); the fixed tower, L/G = 1")
    put("climate.exchanger_UA_ratio_at_wetbulb_band_top", top[5], "1",
        "UA that the Chapter 48 plate exchanger would need (LMTD, same duty, same primary temperatures) if the "
        f"tower returned the cold water at the band top, over the Chapter 48 UA key; wet-bulb {top[0]:.0f} C (tag c)")
    put("cost.poppe_cold_water_excess_over_merkel", cst["Le_1.00"]["Tc"] - cst["merkel_Tc"], "K",
        "cold water of the marching model with evaporation in the water balance minus the Merkel cold water, same fill, "
        "same hot water, same water flow, Lewis factor 1; the hot water is given, the duty is not equal")
    put("dry.NTU_sizing", dry["d0"]["NTU"], "1",
        f"counterflow idealisation sized at dry-bulb {dry['Tdb0']:.1f} C (= {c.T_SEC_IN:.0f} C minus the assumed "
        f"{c.DRY['sizing_approach_K']:.0f} K approach) and air flow {dry['k0']:.0f} x the wet tower's (tag c, A-963)")
    put("dry.cold_water_on_design_day_of_wet_tower", dry["rows"][-1][1], "degC",
        f"the same dry cooler at dry-bulb {dry['rows'][-1][0]:.0f} C, the design dry-bulb of the wet tower (tag c, A-960): "
        "constant approach, so cold water = dry-bulb + approach")
    r20 = [r_ for r_ in cmp_["rows"] if abs(r_[0] - dry["Tdb0"]) < 1e-9][0]
    put("compare.conductance_ratio_dry_to_wet_at_dry_sizing_day", r20[4] / r20[2], "1",
        f"UA/c_p of the dry cooler (k = 3) over KaV of the wet tower, both holding {c.T_SEC_IN:.0f} C at dry-bulb "
        f"{r20[0]:.0f} C, wet-bulb {r20[1]:.0f} C (tag c); a ratio of transfer units, equal conductance per unit "
        "surface is assumed (tag c, A-963)")
    put("water.evaporation", wat["E"], "kg/s",
        "water lost to evaporation in the marching model of the base tower, run with the duty held at ten megawatts (range held, make-up at the cold-water temperature)")
    put("water.evaporation_per_heat_rejected", wat["per_MWh"], "kg/MWh",
        "evaporation per MWh of heat rejected at the base tower; all-latent estimate would be larger by the "
        f"sensible share {wat['sens_share'] * 100:.1f} % of that estimate")
    Cref = c.WAT["cycles_list"][2]
    ref = [r_ for r_ in cyc["rows"] if abs(r_[0] - Cref) < 1e-9][0]
    put("water.blowdown_at_reference_cycles", ref[1], "kg/s",
        f"B = E/(C-1) - D at C = {Cref:.0f} (reference value of the lesson, tag c, A-964); a teaching row, not a recommendation")
    put("water.makeup_at_reference_cycles", ref[2], "kg/s",
        f"M = E + D + B at C = {Cref:.0f} (tag c, A-964)")
    put("water.drift_with_eliminator", drf["D"], "kg/s",
        f"carried-over fraction {c.WAT['drift_carry_fraction'] * 100:.1f} % of the circulating water (tag c, A-964) times the "
        "mass the teaching eliminator lets through (tag c, A-966); an illustration, not a drift rate")
    put("drift.mass_fraction_removed", drf["removed"], "1",
        "mass-weighted capture of the teaching droplet distribution by the teaching eliminator (tag c, A-966)")
    put("scale.primary_return_rise_for_reference_film", scl["rows"][2][5], "K",
        f"rise of the Chapter 48 primary return temperature for a {scl['rows'][2][0]:.2f} mm secondary-side film of "
        f"conductivity {c.SCALE['k_scale_W_mK']:.1f} W/(m K) (tag c, A-965), closed loop, Chapter 48 UA and flows")
    put("legionella.growth_to_dilution_ratio_classroom", wsh["ratio"], "1",
        f"classroom doubling time {c.BIO['doubling_time_h_classroom']:.1f} h (tag c, A-967) over the dilution rate "
        "(blowdown + drift)/circuit water; NOT a statement about any organism or any limit")
    return out
# [end: build]


def main():
    d = build()
    os.makedirs(os.path.dirname(JSON), exist_ok=True)
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, ensure_ascii=False, indent=1)
    from homayoun.report import Report
    r = Report()
    r.line("Chapter 49 hand-over: key, value, unit (all tag m)")
    for k, v in d.items():
        r.line(f"{k[:48]:48s} {v['value']:12.5g} {v['unit']}"[:78])
    r.save("companion/ch49/expected/handover.txt")
    return d


if __name__ == "__main__":
    main()
