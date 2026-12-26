r"""Chapter 48 hand-over (read by name).

Every key carries value, unit, note, tag, source and retrieved (D-929).  The tag is
AUTHORED per value (D-932a): each result below is this book's own arithmetic on
teaching inputs (register ch48, A-940 ... A-954, tag c) and on inputs read by name
from other chapters, so it is `m` (D-936); the note names the tag of every input.
Notes are GENERATED from the same variables that compute the values (D-929b).
These are teaching results of teaching models: not limits, not set points, not
adequacy claims, and no key locates any protective measure.
"""
from __future__ import annotations

import contextlib
import io
import json
import os

import common as c
import l_c
import l_d
import l_e
import l_f
import l_g
import l_h

JSON = os.path.join(c.ROOT, "companion", "ch48", "expected", "handover.json")
SRC = "Chapter 48 teaching models (register ch48, A-940 ... A-957)"


def _quiet(fn):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn()


# [start: build]
def build() -> dict:
    bal, ntu, plate = _quiet(l_c.balance), _quiet(l_d.ntu), _quiet(l_d.plate)
    pool, loss, sysd = _quiet(l_d.pooltemp), _quiet(l_e.loss), _quiet(l_e.system)
    ham, coast, fly = _quiet(l_e.hammer), _quiet(l_f.coast), _quiet(l_f.flywheel)
    drain, sip, unc = _quiet(l_g.drain), _quiet(l_g.siphon), _quiet(l_g.uncover)
    lay, plume = _quiet(l_h.layer), _quiet(l_h.plume)
    src, tank, srf = _quiet(l_h.source), _quiet(l_h.tank), _quiet(l_h.surface)
    P, Qh = c.P_NOM / 1e6, c.Q_TOT * 3600.0
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note,
                    "tag": "m", "source": SRC, "retrieved": c.RETRIEVED}

    put("balance.loop_temperature_rise", bal["dT"], "K",
        f"P/(m cp) at {P:.0f} MW (tag b, TECDOC-233) and {Qh:.0f} m3/h (tag b, TECDOC-643), water properties "
        "at 1.7 bar (tag a). The LOOP rise on the 1000 m3/h flow basis; Chapters 19 and 32 print channel rises on "
        "smaller flow bases, so the three rises are not interchangeable (lesson c3)")
    put("balance.loop_mass_flow", bal["mdot"], "kg/s",
        f"density at {c.T_IN:.1f} C (tag a) times {Qh:.0f} m3/h (tag b)")
    put("exchanger.effectiveness_design", ntu["eps"], "1",
        f"duty {P:.0f} MW over C_min (T_hot_out = inlet temperature, tag b; secondary {c.SEC['T_in_C']:.0f} C and "
        f"{c.SEC['flow_m3_h']:.0f} m3/h, tag c, A-941); counterflow")
    put("exchanger.NTU_design", ntu["NTU"], "1", "UA/C_min of the design rating; UA from the LMTD (lesson d)")
    put("exchanger.UA_required", ntu["UA"], "W/K", "duty over the counterflow LMTD; hot and cold capacity rates as in effectiveness_design")
    put("exchanger.plates_required", plate["Np"], "1",
        f"smallest whole plate count whose UA reaches the requirement; plate {c.HX['plate_width_m']} x {c.HX['plate_length_m']} m, "
        f"gap {c.HX['channel_gap_mm']} mm, Nu constant {c.HX['Nu_C']} (all tag c, A-940; the Nu coefficient is a recalled value, U-470)")
    put("pool.heat_up_time_constant", pool["tau"], "s",
        f"pool heat capacity ({c.V_POOL:.0f} m3, tag c, A-421 of Chapter 22) over the lumped conductance G = eps C_h/(1 - eps) (tag m); well-mixed assumption")
    put("pump.throttle_head_at_design", loss["thr"], "m",
        "head the throttling valve must burn at the design flow so that the pump curve meets the system curve (lesson e2); pump curve tag c, A-943")
    put("hammer.wave_speed", ham["a"], "m/s",
        f"Korteweg speed with K_water {c.HAM['K_water_GPa']} GPa (tag c, recalled, U-474), wall {c.HAM['wall_mm']} mm (tag c, A-945) and "
        f"pipe steel E = {c.E_PIPE_GPA:.0f} GPa read from Chapter 24 materials24.ss304l (tag {c.E_PIPE_TAG})")
    put("hammer.joukowsky_rise", ham["dp_j"], "Pa",
        f"rho a dv for a sudden stop of the loop speed {ham['v']:.2f} m/s (flow tag b over the 0.30 m pipe, tag c, A-944; wave speed as in hammer.wave_speed); the pressure rise of an INSTANT closure, an upper bound for slower ones")
    put("coast.flow_time_constant", coast["tau"], "s",
        "hyperbolic coast-down time constant from the flywheel inertia and the shaft power (Chapter 22 pump, tag c, A-422)")
    put("flywheel.disc_radius", fly["R"], "m",
        f"solid steel disc of constant thickness, thickness/radius {c.FLY['thickness_over_radius']} and density {c.FLY['rho_steel_kg_m3']:.0f} kg/m3 (tag c, A-952)")
    put("flywheel.disc_mass", fly["mass"], "kg", "same disc as flywheel.disc_radius")
    put("flywheel.centre_stress", fly["stress"], "Pa",
        f"stress at the CENTRE of the disc, the largest one (the rim has (1 - nu)/4 rho omega2 R2, 0.42 of it): rho omega2 R2 (3 + nu)/8 for Poisson ratio {c.FLY['nu_steel']} (tag c, recalled, U-474); no allowable stress is stated anywhere")
    put("drain.time_to_quarter_head", drain["t_half"], "s",
        f"Torricelli drain through a {c.INV['drain_pipe_D_m']} m pipe, K = {c.INV['drain_K']}, from {c.INV['break_depth_m']} m to one quarter of that head (tag c, A-947)")
    put("siphon.crest_pressure", sip["pc"], "Pa",
        f"absolute pressure at the crest {c.INV['siphon_crest_above_surface_m']} m above the surface (tag c, A-947), atmospheric pressure at the surface and K_up of the leg")
    put("siphon.maximum_crest_height", sip["zmax"], "m",
        "crest height at which the crest pressure reaches the IF97 vapour pressure (tag a) of the pool water; a physical limit of the siphon, not a design margin")
    put("boiloff.energy_to_uncover", unc["E_tot"], "J",
        f"pool that has first lost {c.INV['break_depth_m']} m of level (tag c, A-947): sensible heat of the 152 m3 left to 100 C plus latent heat of the water above the core top; hfg from the NIST saturation rows (tag a). "
        "Water volume 200 m3 of a 240 m3 geometric pool; structures and racks take 40 m3 (tag c, A-421), spread evenly below 2 m; packed at the bottom instead they give 19 % more. "
        "It bounds BOIL-OFF BY DECAY HEAT ONLY: no heat loss is in it, and evaporation without make-up can lower the level sooner (lesson g4, companion/ch48/expected/l_a_three.txt)")
    put("layer.bulk_richardson_number", lay["Ri"], "1",
        f"g' h/U2 with the layer {c.STRAT['T_layer_C']:.0f} C, thickness {c.STRAT['layer_thickness_m']} m and return flow {c.STRAT['return_flow_m_s']} m/s (tag c, A-950); "
        "NOT to be compared with 0.25: that value belongs to the gradient number, layer.gradient_richardson_number")
    put("layer.gradient_richardson_number", lay["Rig"], "1",
        f"g' delta/U2 with the interface thickness {c.STRAT['interface_thickness_m']} m (tag c, A-950), same layer and return flow; "
        f"the critical value {c.STRAT['mixing_Ri_crit']} belongs to this number and is recalled (U-475)")
    put("layer.holding_power", lay["tot"], "W", "extra heat over a cool pool: interface conduction plus the evaporation at the layer temperature minus the evaporation at 38 C (lesson h). No wall term: the 0.8 kW/K of A-421 already contains evaporation. "
        f"Inputs: layer {c.STRAT['T_layer_C']:.0f} C, thickness and interface (tag c, A-950); pool 38 C (tag c, A-421 of Chapter 22); "
        f"room air, humidity, h_air and Lewis number (tag c, A-948); latent heat h_fg(T) derived in lesson g5 from the IF97 region-4 coefficients (tag b) "
        f"and the water density rows (tag a), NOT the recalled {c.EVAP['hfg_MJ_kg']} MJ/kg of A-948 (which would give about 1.3 % more)")
    put("plume.buoyancy_flux_after_trip", plume["B"], "m4/s3",
        "g beta P/(rho cp) one hour after a one-cycle trip, decay power on the ENDF/B-VIII.0 summation basis (Chapter 22, tag m)")
    put("n16.pipe_inventory", src["inv"], "Bq",
        "C0 Q/lambda: concentration at the core exit and flow through the CHANNELS (both Chapter 32, tag m), endless pipe, plug flow; "
        "using the whole loop flow instead would be 16.8 % higher")
    put("n16.decay_tank_factor_plug", tank["pf"], "1", f"exp(-lambda tau), tau = {c.N16T['decay_tank_hold_s']:.0f} s (tag c, A-951)")
    put("n16.decay_tank_factor_mixed", tank["mx"], "1", "1/(1 + lambda tau), same tau, one well-mixed tank")
    put("n16.decay_tank_factor_cells", tank["ns"], "1",
        f"(1 + lambda tau/N)^-N for N = {c.N16T['tank_baffle_n_cells']} cells in series, same total volume")
    put("n16.surface_kerma_per_concentration", srf["k"] * 1e6, "uGy/h per Bq/cm3",
        "uncollided air kerma at the water surface per unit concentration of a semi-infinite pool, photon lines >= 30 keV of Chapter 32 and "
        "NIST mu, mu_en (tag a). A LOWER bound: no buildup is applied and the book holds water buildup only to 2 MeV, so the looseness is not quantified")
    return out
# [end: build]


def main():
    d = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
    lines = [f"{k:42s} {v['value']:.6e} {v['unit']}" for k, v in d.items()]
    with open(JSON.replace(".json", ".txt"), "w", encoding="utf-8", newline="\n") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
