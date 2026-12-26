r"""Chapter 50 hand-over (read by name).

Every key carries value, unit, note, tag, source and retrieved (D-929).  The tag is
AUTHORED per value (D-932a): each result below is this book's own arithmetic on
inputs of register ch50 (A-980 ... A-993, tags b and c) and on inputs read by name from
other chapters, so it is `m` (D-936); the note names the tag of every input and is
GENERATED from the variables that compute the value (D-929b).  Teaching results of
teaching models: not specifications, not limits, not set points, not release figures."""
from __future__ import annotations

import contextlib
import io
import json
import os

import common as c
import l_c, l_d, l_e, l_f, l_g, l_h, l_q

JSON = os.path.join(c.ROOT, "companion", "ch50", "expected", "handover.json")
SRC = "Chapter 50 teaching models (register ch50, A-980 ... A-993)"


def _q(fn):
    with contextlib.redirect_stdout(io.StringIO()):
        return fn()


# [start: build]
def build() -> dict:
    ion, cond = _q(l_c.ion), _q(l_c.cond)
    film, pit, far = _q(l_d.film), _q(l_d.pit), _q(l_d.faraday)
    eqm, front, loop, load = _q(l_e.equilibrium), _q(l_e.front), _q(l_e.loop), _q(l_e.load)
    filt, act, bal, tri = _q(l_f.filt), _q(l_g.act), _q(l_g.balance), _q(l_g.tritium)
    res = _q(l_h.resin)
    rng, ald = _q(l_q.loads), _q(l_q.aluminium)
    out = {}

    def put(key, value, unit, note):
        out[key] = {"value": float(value), "unit": unit, "note": note,
                    "tag": "m", "source": SRC, "retrieved": c.RETRIEVED}

    put("water.neutral_pH_38C", ion[38.0][1], "1",
        "pKw/2 with pKw from IAPWS R11-24 (tag b, A-980) at the density of the book's water table (tag a)")
    put("water.pH_air_equilibrium", cond["pH"], "1",
        f"pure water at 25 C with CO2 at {c.P_CO2} atm (tag c, A-982), K_H = {c.co2_const(25.0)[0]:.4f} mol/(L atm) and "
        f"Ka1 = {c.co2_const(25.0)[1]:.3e} (PHREEQC database, tag b)")
    put("water.conductivity_air_equilibrium", cond["kap_co2"] * 1e6, "uS/cm",
        f"25 C: sum over H+, HCO3- and OH- with lam_H = {c.LAM['H']:.1f}, lam_HCO3 = {c.LAM['HCO3']:.1f}, "
        f"lam_OH = {c.LAM['OH']:.1f} S cm2/eq from PHREEQC diffusion coefficients (tag b, A-981), on the water.pH_air_equilibrium solution")
    put("al.solubility_minimum_pH", film["pmin"], "1",
        "25 C, gibbsite, five dissolved species, constants of the PHREEQC database (tag b, A-983); the pH is the same for the "
        "fresh amorphous hydroxide, whose solubility is several hundred times larger")
    put("al.window_width_at_threshold", film["hi"] - film["lo"], "1",
        f"pH interval over which gibbsite (25 C) stays below the drawing level {c.AL_LEVEL:.0e} mol/L (tag c, A-983); a solubility, "
        "not a corrosion rate and not a protective range; the amorphous hydroxide has no such interval")
    put("corrosion.penetration_per_uA_cm2", far["p1"] * 365.25 * 86400 * 1e4, "um/a",
        f"Faraday's law for aluminium (z = 3): molar mass {c.M_AL:.4f} g/mol (tag a), density {c.RHO_AL} g/cm3 (tag b), "
        "F = NA e from the book constants (tag a)")
    cb = c.corrosion_budget()
    put("corrosion.ionic_load_uniform", cb["eq_d"], "eq/d",
        f"UPPER estimate, all aluminium taken as Al3+ in the water: uniform j = {cb['j']} uA/cm2 (tag c, A-985) over {cb['A']:.2f} m2 of plate (meat strip of the benchmark, tag b; a lower bound)")
    put("corrosion.particle_release", filt["particles"]["particles_g_d"], "g/d",
        f"boehmite formed from the aluminium of corrosion.ionic_load_uniform times (1 - retained fraction "
        f"{c.GRIESS_FACTS['value']['retained_fraction']}, Chapter 24 tag b)")
    put("pit.chloride_share_of_total_current", pit["share"], "1",
        f"Cl- share of the TOTAL current in water of 2.5 uS/cm with {c.PIT['Cl_bulk_ueq_L']} ueq/L chloride "
        "(tag c, A-984) and the conductivity per equivalent of A-981 (tag b)")
    put("exchange.mixed_bed_sodium_leakage", eqm["mixed"], "eq/L",
        f"Na+ left in solution from K = y/(1-y) c_H/c_Na with resin Na fraction y = {c.RES['y_end']} (tag c) "
        f"and selectivity K = {c.RES['K_Na_H']} (tag c) and the H+ held at 1e-7 eq/L by the anion half of a mixed bed "
        "(tag c); ONE equilibrium contact, not the outlet of a real column")
    put("resin.front_capacity_used", front["u"], "1",
        f"1 - t_mt/(2 EBCT): t_mt = {c.MTZ['t_mt_s']} s (tag c, A-987); EBCT from Chapter 55's bed and bypass flow "
        "(A-1085, tag c)")
    put("loop.efold_time_register_volume", loop["register"]["k"] ** -1, "h",
        f"V/(eta Q) with V = {c.V_REG:.0f} m3 (the register's pool, tag c), eta and Q from Chapter 55's A-1085 (tag c)")
    put("loop.efold_time_geometry_volume", loop["geometry"]["k"] ** -1, "h",
        f"V/(eta Q) with V = 24 x 10 = {c.V_GEOM:.0f} m3 (the register's own area and depth, tag c); "
        "geometry without structures, kept for readers of the key; the water volume is 200 m3")
    put("loop.steady_concentration_per_source", 1.0 / (c.RESIN55["removal_eff"] * c.RESIN55["bypass_flow_m3_h"] / 3600.0),
        "Bq/m3 per (Bq/s)", "S/(eta Q) for a long-lived species with eta and Q from Chapter 55's A-1085 (tag c); "
        "independent of the pool volume")
    put("load.co2_lake_surface", load["lake"], "eq/d",
        f"CO2 uptake with the windless-lake transfer velocity {c.kL_lake(c.T_POOL):.2e} m/s (Cole and Caraco 1998, tag b, Schmidt "
        "corrected to 38 C) and the pool kept below saturation by the resin loop (A-1085, tag c); one equivalent per molecule")
    put("load.co2_ceiling_quiet_surface", load["lo"], "eq/d",
        f"ceiling of CO2 ingress, kL = {c.KL['kL_low_m_s']:.0e} m/s (tag c, A-988), saturation from A-982 (tag c), "
        f"surface {c.A_SURF:.0f} m2 (tag c, A-421)")
    put("load.co2_ceiling_stirred_surface", load["hi"], "eq/d",
        f"as load.co2_ceiling_quiet_surface with kL = {c.KL['kL_high_m_s']:.0e} m/s (tag c, A-988)")
    bal = "the pool in balance between the air and the resin loop (A-1085, tag c), saturation from A-982 (tag c)"
    put("load.co2_quiet_surface", rng["air"]["low"], "eq/d", f"kL = {c.KL['kL_low_m_s']:.0e} m/s (tag c, A-988); {bal}")
    put("load.co2_stirred_surface", rng["air"]["high"], "eq/d", f"kL = {c.KL['kL_high_m_s']:.0e} m/s (tag c, A-988); {bal}")
    put("load.corrosion_gibbsite_saturated", rng["gib"], "eq/d",
        "water saturated with gibbsite at pH 6, 25 C (A-983, tag b), through the bed at eta Q (A-1085, tag c), three equivalents per atom")
    put("load.total_low", rng["lo"], "eq/d", "load.co2_quiet_surface + evaporation.makeup_ion_load + load.corrosion_gibbsite_saturated")
    put("load.total_middle", rng["mid"], "eq/d", "load.co2_lake_surface + evaporation.makeup_ion_load + corrosion.ionic_load_uniform")
    put("load.total_high", rng["hi"], "eq/d", "load.co2_stirred_surface + evaporation.makeup_ion_load + corrosion.ionic_load_uniform")
    put("resin.mixed_bed_sites_each_kind", rng["each"], "eq",
        f"Chapter 55's bed volume (A-1085, tag c) with equal numbers of cation sites ({c.SITES['cation_eq_L']} eq/L) and anion sites "
        f"({c.SITES['anion_eq_L']} eq/L), IAEA NP-T-5.2 Tables 4 and 5 (tag b)")
    put("resin.anion_front_time_middle_load", rng["life"], "d",
        "resin.front_capacity_used x resin.mixed_bed_sites_each_kind over the load on the anion sites (load.co2_lake_surface + "
        "evaporation.makeup_ion_load); the cation sites last longer")
    put("filter.beta_ratio", filt["beta"], "1",
        f"exp(lambda_f L) with lambda_f = {c.FIL['lam_f_per_cm']} /cm and L = {c.FIL['depth_cm']} cm (tag c, A-990)")
    put("activation.core_fraction_register_volume", act["eff"]["register"]["f"], "1",
        f"Q t_c/V: loop flow {c.Q_LOOP_M3_H:.0f} m3/h (tag b), t_c = H/v with H = {c.H_ACTIVE_M} m (tag b) and "
        f"v = {c.V_CHANNEL:.3f} m/s (Chapter 20 hand-over, tag m), V = {c.V_REG:.0f} m3 (tag c)")
    put("tritium.saturation_register_volume", tri["res"]["register"]["A_ss"], "Bq",
        f"D(n,gamma)T in the loop water at the core thermal flux {c.PHI_TH:.3e} n/(cm2 s) (tag b) diluted by the core fraction; "
        f"times the Maxwell factor {c.west():.4f}; deuterium abundance {c.X_D} (tag b, A-992); sink = evaporation at 38 C "
        "from Chapter 48's code (tag m) plus decay; the resin removes none")
    put("tritium.evaporation_over_decay", tri["res"]["register"]["kE"] / tri["lamT"], "1",
        "E/(V lambda_T): evaporation 38 C from Chapter 48's code (tag m) over V = 200 m3 (tag c) against "
        "lambda_T from the book's decay data (tag a); register volume")
    put("waste.resin_hydrogen_per_year", res["mol_year"], "mol/a",
        f"G(H2) = {c.HYD['G_H2_per_100eV']} /100 eV (tag b, A-992; resins 0.3 to 0.8), absorbed gamma fraction "
        f"{c.RDOSE['absorbed_gamma_fraction']} (tag c), activity from Chapter 55's A-1085 at changeout (tag c)")
    put("evaporation.makeup_ion_load", load["mk"], "eq/d",
        f"Chapter 48's evaporation {load['E']:.4f} m3/d at 38 C (tag m) times {c.MK['makeup_uS_cm']} uS/cm make-up "
        f"converted with lam = {c.MK['lam_mean_S_cm2_eq']} S cm2/eq (tag c, A-989)")
    return out
# [end: build]


def main():
    h = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(h, fh, ensure_ascii=False, indent=1)
    from homayoun.report import Report
    r = Report()
    r.line(f"Chapter 50 hand-over: {len(h)} keys, every one tag m (computed by this book)")
    for k, v in h.items():
        r.line(f"{k}")
        r.line(f"    {v['value']:.6g} {v['unit']}")
    r.save(c.out("handover"))
    return h


if __name__ == "__main__":
    main()
