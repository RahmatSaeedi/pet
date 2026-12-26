"""Chapter 46 hand-over (D-929 schema): {value, unit, note, tag, source, retrieved}.
Every key is a result of this chapter's own arithmetic, tag "m" (D-936); the
note names each input and its tag and is GENERATED from the variables that
compute the value (D-929b).  The teaching inputs are (c) and live in the
register group ch46, never in the hand-over.  Key names say WHICH object or
basis (D-932b).  Writes expected/handover.json."""
from __future__ import annotations

import json
import math
import os

import numpy as np

import common as c
import l_hdc
from common import m, ROOT

JSON = os.path.join(ROOT, "companion", "ch46", "expected", "handover.json")
SRC = "Chapter 46 model (companion/ch46)"


def build() -> dict:
    out = {}

    def put(key, value, unit, note, tag="m", source=SRC):
        assert note and source and c.RETRIEVED and tag in ("a", "b", "c", "m")
        if source == SRC:
            # name the upstream chain wherever the note says a value was read (S5)
            up = []
            if "Chapter 33" in note or "Ch 33" in note:
                up.append("reads Chapter 33 attenuation/buildup keys and Medium class")
            if "Ch 29" in note or "Chapter 29" in note:
                up.append("iron density via Chapter 29 (NIST)")
            if "Ch 34" in note or "Chapter 34" in note:
                up.append("Chapter 34 NIST mu_en/rho overlay")
            if "Ch 24" in note or "Chapter 24" in note:
                up.append("Chapter 24 concrete_field")
            if up:
                source = SRC + "; " + "; ".join(up)
        out[key] = {"value": float(value), "unit": unit, "note": note, "tag": tag,
                    "source": source, "retrieved": c.RETRIEVED}

    L, h, b, t = c.POOL["half_length_m"], c.POOL["depth_m"], c.POOL["width_m"], c.POOL["wall_thickness_m"]
    g = m.g_n()
    geom = f"pool 2L = {2 * L:g} m, depth {h:g} m, width {b:g} m (c, A-1520)"
    spec = (f"Sa impulsive {c.SEIS['sa_impulsive_g']:g} g, convective {c.SEIS['sa_convective_g']:g} g "
            "(c, A-1525)")
    mi = m.mass_impulsive_ratio_series(L, h)
    m1 = m.mass_mode_ratio(1, L, h)
    M = 2 * m.RHO_W * L * h * b
    put("housner.reference_pool.impulsive_mass_fraction", mi, "-",
        f"M_i/M from the exact potential-flow series (Lesson d2), {geom}; water density 1000 kg/m3 (a, Ch 2)")
    put("housner.reference_pool.convective_mass_fraction_mode1", m1, "-",
        f"m_1/M of the first sloshing mode, {geom}")
    put("housner.reference_pool.sloshing_period_mode1", m.period_mode(1, L, h), "s",
        f"T_1 = 2 pi / sqrt(g k tanh(k h)), k = pi/(2L), {geom}; g = 9.80665 m/s2 (a, exact by definition)")
    put("housner.reference_pool.surface_rise_per_unit_Sa_over_g", m.eta_wall_max(L, 1.0), "m",
        f"peak first-mode surface rise at the wall per unit Sa/g, (8L/pi^2) with L = {L:g} m (c, A-1520)")
    put("housner.reference_pool.impulsive_base_shear", mi * M * c.SEIS["sa_impulsive_g"] * g / 1e3, "kN",
        f"M_i x Sa_i x g, {geom}; {spec}")
    put("housner.reference_pool.convective_base_shear", m1 * M * c.SEIS["sa_convective_g"] * g / 1e3, "kN",
        f"m_1 x Sa_c x g, {geom}; {spec}")
    put("hydrostatic.reference_pool.base_moment_per_metre", m.moment_per_width(h) / 1e3, "kN m/m",
        f"rho g h^3 / 6 at the wall base, water depth {h:g} m (c, A-1520), rho 1000 kg/m3 (a, Ch 2)")
    put("hydrostatic.reference_pool.uncracked_extreme_stress", m.cantilever_stress(h, t) / 1e6, "MPa",
        f"6M/t^2, uncracked cantilever wall, depth {h:g} m and thickness {t:g} m (c, A-1520)")
    Ee = c.E_PA * c.MECH["creep_factor"]
    dT = c.TEMPS["water_C"] - c.TEMPS["ambient_C"]
    put("wall.thermal_gradient.clamped_surface_stress",
        Ee / (1.0 - c.NU) * c.ALPHA * dT / 2 / 1e6, "MPa",
        f"E_eff alpha dT/(2(1-nu)) with E {c.MECH['E_GPa']:g} GPa times creep factor "
        f"{c.MECH['creep_factor']:g}, nu {c.NU:g}, "
        f"alpha {c.ALPHA:g} /K, dT {dT:g} K (all c, A-1521, A-1524); an UPPER bound that assumes the curvature "
        "is fully prevented, the free plate is stress-free for a linear gradient")
    muen = m.muen_conc_cm()
    mu = c.mu33("concrete", "1MeV")
    put("gamma_heating.concrete_1MeV.mu_en_linear", muen, "1/cm",
        "NIST mu_en/rho of ordinary concrete at 1.0 MeV (a, data/nuclear.d/ch34.yml) times the NIST density 2.300 g/cm3 (a)",
        source="NIST XrayMassCoef (Hubbell and Seltzer), read 2026-12-03 by Chapter 34; " + SRC)
    put("gamma_heating.concrete_1MeV.absorbed_fraction_local", muen / mu, "-",
        "mu_en / mu: mu_en as above (a); mu = Chapter 33 attenuation.concrete.1MeV.mu_per_cm_no_coherent "
        "(m, narrow beam WITHOUT coherent scattering, the convention of its buildup tables)")
    put("gamma_heating.concrete_1MeV.W_per_m3_per_unit_energy_fluence_rate", m.heating_rate(1.0, muen),
        "W/m3 per MeV/(cm2 s)", "mu_en x 1.602177e-13 J/MeV x 1e6 cm3/m3, mu_en as above (a)")
    xx = np.linspace(0, t, 3001)
    psi = c.GAM["psi_mid_MeV_cm2_s"]
    q0 = m.heating_rate(psi, muen)
    Tm = m.T_profile(xx, t, c.TEMPS["water_C"], c.TEMPS["ambient_C"], q0, c.K_C, mu * 100.0)
    No = m.T_profile(xx, t, c.TEMPS["water_C"], c.TEMPS["ambient_C"], 0.0, c.K_C, mu * 100.0)
    put("gamma_heating.reference_wall.peak_excess_mid_field", float((Tm - No).max()), "K",
        f"largest temperature excess caused by heating, face field {psi:.0e} MeV/(cm2 s) 1 MeV (c, A-1526), "
        f"k {c.K_C:g} W/(m K) (c, A-1522), wall {t:g} m, faces {c.TEMPS['water_C']:g}/{c.TEMPS['ambient_C']:g} degC (c, A-1524); "
        "PRIMARY attenuation only, buildup not counted (it raises the heating at depth, Lesson f2)")
    T_life = c.LIFE["life_years"] * 365.25 * 86400.0
    put("gamma_heating.reference_wall.life_dose_mid_field", q0 / c.RHO_C * T_life, "Gy",
        f"q0/rho x {c.LIFE['life_years']:g} years (c, A-1531), face field {psi:.0e} MeV/(cm2 s) (c, A-1526), "
        "primary attenuation, face value")
    for name, f in zip(("iron_light", "iron_mid", "iron_heavy"), c.HDC["iron_mass_fractions"][1:]):
        med, rho = m.hdc_medium(f)
        mu_f = float(med.mu(1.0, "total"))
        basis = f"ordinary concrete plus iron aggregate at mass fraction {f:g} (c, A-1530); Chapter 33 Medium class"
        put(f"hdc.{name}.density", rho, "g/cm3", f"volume-additive density, {basis}; iron 7.874 g/cm3 (a, NIST via Ch 29)")
        put(f"hdc.{name}.mu_1MeV_no_coherent", mu_f, "1/cm", f"narrow-beam mu WITHOUT coherent scattering at 1 MeV, {basis}")
        med0, rho0 = m.hdc_medium(0.0)
        mu0 = float(med0.mu(1.0, "total"))
        tb = lambda mfp: c.buildup_at("concrete", "1MeV", min(max(mfp, 1.0), 10.0))
        xr = l_hdc.thickness_cm(mu_f, tb) / l_hdc.thickness_cm(mu0, tb)
        put(f"hdc.{name}.thickness_ratio_equal_attenuation", xr, "-",
            f"thickness for transmission {l_hdc.ATTEN:g} with the Chapter 33 concrete buildup B(1 MeV) divided by the "
            f"ordinary-concrete thickness, {basis}; buildup of iron would change the ratio by under 1 %, see Lesson g")
        put(f"hdc.{name}.mass_ratio_equal_attenuation", xr * rho / rho0, "-",
            f"thickness ratio times density ratio, {basis}")
    dT_ad = m.adiabatic_rise(c.HYD["heat_kJ_per_kg_cement"], c.HYD["cement_kg_m3"], c.RHO_C, c.CP)
    put("mass_concrete.adiabatic_rise_infinite_age", dT_ad, "K",
        f"Q C/(rho cp), Q {c.HYD['heat_kJ_per_kg_cement']:g} kJ/kg, C {c.HYD['cement_kg_m3']:g} kg/m3 (c, A-1527), "
        f"rho {c.RHO_C:g} kg/m3 and cp {c.CP:g} J/(kg K) (c, A-1521, A-1522)")
    a = m.diffusivity(c.K_C, c.RHO_C, c.CP) * 86400.0
    for H in (1.0, 3.0):
        pk, tp = m.peak_midplane(H, a, dT_ad, c.HYD["tau_hydration_d"])
        put("mass_concrete." + f"lift_{H:.1f}m".replace(".", "p") + ".fixed_face_peak_rise", pk, "K",
            f"exact modal series, both faces held at the placing temperature (any film on the faces gives a higher peak; the adiabatic rise "
            f"{dT_ad:.2f} K is the ceiling), tau {c.HYD['tau_hydration_d']:g} d (c, A-1527), k {c.K_C:g} W/(m K) (c)")
    import l_vaultwall as vw
    d = vw.report(c.T_VAULT)
    base = (f"wall {c.T_VAULT:.4f} m (Chapter 34 vault.wall_concrete.zone_a), film {vw.H_F:g} W/(m2 K) on both faces (c, A-1533), "
            f"heat and time constant (c, A-1527); one-dimensional, 60 slices, run until cooled")
    put("mass_concrete.vault_wall.centre_peak_rise", d["peak"], "K", "peak of the centre above the placing temperature, " + base)
    put("mass_concrete.vault_wall.mean_peak_rise", d["mean_peak"], "K", "peak of the mean over the thickness, " + base)
    put("mass_concrete.vault_wall.centre_peak_time", d["t_peak"], "d", "time of the centre peak after placing, " + base)
    put("mass_concrete.vault_wall.max_centre_face_difference", d["dmax"], "K", "largest centre minus face temperature, " + base)
    put("mass_concrete.vault_wall.held_strain_final", d["strain"], "1e-6",
        f"K1 R alpha dT_mean with R {vw.RESTRAINT:g} and K1 {vw.RELAX:g} (b, A-1534), alpha {c.ALPHA:g} (c, A-1521); " + base)
    phi = c.REIN["bar_diameter_mm"] * 1e-3
    rho_s, tau, Es = c.REIN["steel_ratio_eff"], c.REIN["bond_stress_MPa"] * 1e6, c.REIN["E_steel_GPa"] * 1e9
    lt = m.transfer_length(phi, c.FCT, rho_s, tau)
    s2 = m.first_crack_steel_stress(c.FCT, rho_s, Es / c.E_PA)
    w = lt * s2 / Es
    put("cracking.reference_wall.first_crack_width", w * 1e3, "mm",
        f"l_t sigma_s2/E_s, bar {c.REIN['bar_diameter_mm']:g} mm, effective ratio {rho_s:g}, bond {c.REIN['bond_stress_MPa']:g} MPa "
        f"(c, A-1528), f_ct {c.MECH['f_ct_MPa']:g} MPa (c, A-1521); constant-bond model")
    q = m.crack_flow_per_length(w, m.p_hydro(h), c.LEAK["viscosity_Pa_s"], t, c.LEAK["reduction_factor"])
    put("leakage.reference_wall.litres_per_day_per_metre_of_crack", q * 86400e3, "L/day/m",
        f"cubic law with head at the pool bottom (depth {h:g} m, wall {t:g} m), viscosity {c.LEAK['viscosity_Pa_s']:g} Pa s "
        f"and reduction factor {c.LEAK['reduction_factor']:g} (c, A-1529); the reduction factor is a teaching number spanning an order of magnitude")
    L_ = c.LINER
    put("liner.stainless_on_concrete.warmup_mismatch_stress",
        m.liner_mismatch_stress(L_["E_GPa"] * 1e9, L_["nu"], L_["alpha_per_K"], c.ALPHA, dT) / 1e6, "MPa",
        f"E/(1-nu) (alpha_liner - alpha_concrete) dT with dT {dT:g} K (c, A-1523, A-1521, A-1524); liner held by the concrete")
    return out


def load() -> dict:
    with open(JSON, encoding="utf-8") as fh:
        return json.load(fh)


def run():
    v = build()
    with open(JSON, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(v, fh, ensure_ascii=False, indent=1)
    print(f"hand-over: {len(v)} keys written to {os.path.relpath(JSON, ROOT)}")
    return v


if __name__ == "__main__":
    run()
