"""What Chapter 23 hands to the chapters after it, by name: gamma heating at
the trap centre, the heat source of the teaching capsules, the temperature
chain, the screening numbers and the transient of the TeO2 capsule. Every
number is computed here from the same functions as the lessons; none is a
limit, an acceptance criterion or a design value.

    python companion/ch23/handover.py

Writes expected/handover.json.
"""
import contextlib
import io
import json
import os

from common import HERE, core_geometry, data
import capsule
import l_neutron
import l_photon_mc
import summation
from l_capture import budget
from l_core import core_heating
from l_screening import sensitivities
from l_source import sources
from l_transient import lumped_params

JSON = os.path.join(HERE, "expected", "handover.json")
MC = ("ENDF/B-VIII.0 fission energies and prompt spectrum, NIST photon coefficients (a); benchmark power and "
      "geometry, IAEA-TECDOC-233 (b); power map of Chapter 15, flux of Chapter 18, photon Monte Carlo of "
      "Chapter 23 (m)")
CAP = MC + "; capsule shape, conductivities, accommodation, water velocity: teaching values A-440 ... A-448 (c)"
WHERE = "centre of the flux trap, middle of the core height, 10 MW"


def build() -> dict:
    with contextlib.redirect_stdout(io.StringIO()):
        src = sources()
    out = {}

    def put(key, value, unit, note, source, tag="m"):
        out[key] = {"value": value, "unit": unit, "note": note, "tag": tag, "source": source,
                    "retrieved": "2026-12-11"}

    b = budget()
    c = core_heating()
    put("photons.born_in_core", b["photons"], "MeV per fission",
        "prompt and delayed fission photons, captures in U, Al and H inside the core, Al-28 decay; no "
        "bremsstrahlung", MC)
    put("photons.share_of_power", b["photons"] / b["total"], "-",
        "photon energy born in the core over the energy deposited per fission, equilibrium", MC)
    put("core.photon_source", c["src"], "W/cm3", f"core average, {core_geometry()['volume']:.0f} cm3", MC)
    ph = src["q_gamma"]
    for m, v in ph["thin"].items():
        put(f"trap.photon_heating.small_piece.{m}", v, "W/g",
            f"{WHERE}; a small piece in the water of the trap, no capsule around it", MC)
    put("trap.neutron_heating.water", src["qn_water"], "W/g",
        f"{WHERE}; elastic scattering of fast neutrons, neutron Monte Carlo of Chapter 23", MC)
    put("trap.factor_mean_to_centre", l_neutron.to_centre_midplane(), "-",
        "thermal flux: centre of the trap at the middle of the height over the mean of the trap",
        "Chapter 17 (centre over mean of the section) and IAEA-TECDOC-233 (axial mean over midplane)")
    for n, d in src["targets"].items():
        put(f"capsule.{n}.heating", d["q"], "W/g",
            f"{WHERE}; photons inside the capsule, fast neutrons and reactions in the body; 1 sd 25 % (c)", CAP)
        put(f"capsule.{n}.linear_power", d["q1"] * 100, "W/m", f"{WHERE}; target only, without the wall", CAP)
    for gas in ("He", "Ar"):
        s = sensitivities("TeO2", src, gas)
        x = s["base"]
        for k, lab in (("t_c", "centre"), ("t_s", "surface"), ("t_wi", "wall_inner"), ("t_wo", "wall_outer")):
            put(f"capsule.TeO2.{gas}.T_{lab}", x[k], "C",
                f"{WHERE}; steady, gap 50 um as assembled, water 2 m/s and 40 C; a computed temperature, "
                "not a limit", CAP)
        put(f"capsule.TeO2.{gas}.u_T_centre", s["uT"]["t_c"], "K",
            "one standard deviation from the teaching uncertainties A-448; no model error in it", CAP)
        put(f"capsule.TeO2.{gas}.h_gap", x["gap"]["h"], "W/(m2 K)", "gas and radiation, on the target surface", CAP)
        hot = capsule.chain("TeO2", gas=gas, src=src, expansion=True)
        put(f"capsule.TeO2.{gas}.T_centre_gap_expanded", hot["t_c"], "C",
            f"{WHERE}; steady, gap 50 um when assembled at 20 C and narrowed by the thermal expansion of "
            f"target and wall to {hot['delta'] * 1e6:.1f} um (fixed-point iteration); a computed temperature, "
            "not a limit", CAP)
        put(f"capsule.TeO2.{gas}.gap_width_hot", hot["delta"] * 1e6, "um",
            "gas gap after the thermal expansion of target and wall, steady at power", CAP)
    cold = {g: capsule.chain("TeO2", gas=g, src=src)["t_c"] for g in ("He", "Ar")}
    hot = {g: capsule.chain("TeO2", gas=g, src=src, expansion=True)["t_c"] for g in ("He", "Ar")}
    put("capsule.TeO2.centre_difference_Ar_He.gap_as_assembled", cold["Ar"] - cold["He"], "K",
        "argon capsule centre minus helium capsule centre, both gaps 50 um as assembled", CAP)
    put("capsule.TeO2.centre_difference_Ar_He.gap_expanded", hot["Ar"] - hot["He"], "K",
        "argon capsule centre minus helium capsule centre, both gaps narrowed by thermal expansion", CAP)
    lp = lumped_params(src, capsule.chain("TeO2", src=src))
    put("capsule.TeO2.time_constant", lp["tau"], "s", "target and wall as one lump, helium", CAP)
    put("capsule.TeO2.adiabatic_rate", src["targets"]["TeO2"]["q"] / lp["cp_t"], "K/s",
        "target alone, full heating, no heat removed", CAP)
    for t in (1.0, 10.0, 60.0, 600.0, 3600.0):
        put(f"shutdown.photon_heating.after_{t:.0f}_s", summation.after_shutdown()[t]["sum_ph"], "-",
            "photon heating after shutdown over that at power, 30 d at constant power before",
            "Chapter 22 summation, ENDF/B-VIII.0 (m); photon share of Chapter 23 (m)")
    return out


def main() -> None:
    out = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(out, fh, indent=1, ensure_ascii=False)
        fh.write("\n")
    print(len(out), "keys")


if __name__ == "__main__":
    main()
