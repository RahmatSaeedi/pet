"""Lesson 13-c: constants of the two-node teaching thermal model (A-240, A-241).

Fuel node = UAlx-Al meat + Al clad of the 551 plates; coolant node = water in
the 551 channels; heat transfer by Dittus-Boelter at the mean coolant
temperature at 10 MW; NIST water properties at 1.7 bar.
"""
from __future__ import annotations

from common import P_NOM, thermal, thermal_parts
from homayoun.report import Report


# [start: solve]
def solve():
    p = thermal_parts(P_NOM)
    tau_f = p["Cf"] / p["hA"]                         # fuel node time constant
    tau_c = p["C_cool"] / (p["hA"] + 2 * p["Wcp"])    # coolant node
    tau_1 = (p["Cf"] + p["C_cool"]) / (2 * p["Wcp"])  # one-node model
    return p, tau_f, tau_c, tau_1
# [end: solve]


def main():
    p, tau_f, tau_c, tau_1 = solve()
    h = p["hyd"]
    rep = Report()
    rep.line("Two-node thermal model of the HRR core at 10 MW (teaching model)")
    rep.kv("plates = flow channels", p["g"]["n"], "d")
    rep.kv("heat capacity, meat", p["C_meat"] / 1e3, ".2f", "kJ/K")
    rep.kv("heat capacity, clad", p["C_clad"] / 1e3, ".2f", "kJ/K")
    rep.kv("heat capacity, fuel node Cf", p["Cf"] / 1e3, ".2f", "kJ/K")
    rep.kv("water in the channels", p["v_cool"] * 1e3, ".2f", "L")
    rep.kv("heat capacity, coolant Cc", p["C_cool"] / 1e3, ".1f", "kJ/K")
    rep.kv("mass flow", p["mdot"], ".2f", "kg/s")
    rep.kv("flow heat capacity W cp", p["Wcp"] / 1e6, ".4f", "MW/K")
    rep.line()
    rep.kv("channel velocity", h["v"], ".3f", "m/s")
    rep.kv("hydraulic diameter", h["Dh"] * 1e3, ".3f", "mm")
    rep.kv("Reynolds number", h["Re"], ".0f")
    rep.kv("Prandtl number", h["Pr"], ".3f")
    rep.kv("Nusselt (Dittus-Boelter)", h["Nu"], ".2f")
    rep.kv("film coefficient h", h["h"], ".0f", "W/(m2 K)")
    rep.kv("heated area", p["area"], ".2f", "m2")
    fd = thermal().fd                                 # direct to water
    rep.kv("mean heat flux, all of P / A", p["q2"] / 1e3, ".1f", "kW/m2")
    rep.kv("  through the clad, (1-f_d) P / A", (1 - fd) * p["q2"] / 1e3,
           ".1f", "kW/m2")
    rep.line()
    rep.kv("coolant rise inlet->outlet", P_NOM / p["Wcp"], ".2f", "K")
    rep.kv("film drop per all of P (R P)", p["dT_film"], ".2f", "K")
    rep.kv("  with (1-f_d) P, the state at 10 MW", (1 - fd) * p["dT_film"],
           ".2f", "K")
    rep.kv("clad drop", p["dT_clad"], ".3f", "K")
    rep.kv("meat drop centre->surface", p["dT_meat"], ".3f", "K")
    rep.kv("effective hA (film + conduction)", p["hA"] / 1e3, ".1f", "kW/K")
    rep.line()
    rep.kv("fuel node time constant Cf/hA", tau_f, ".4f", "s")
    rep.kv("coolant node time constant", tau_c, ".4f", "s")
    rep.kv("one-node time constant", tau_1, ".4f", "s")
    rep.kv("channel transit time", p["transit"], ".4f", "s")
    rep.save("companion/ch13/expected/thermal_params.txt")


if __name__ == "__main__":
    main()
