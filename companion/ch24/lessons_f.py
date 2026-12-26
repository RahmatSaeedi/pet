"""Chapter 24, group f (dispersion fuel): outputs of lessons f-dispersion,
f-fission, f-swelling and f-blister.

    python companion/ch24/lessons_f.py
"""
from __future__ import annotations

import math

from common import R, Report, model, read_kv, nuc, ch14_mwd, fissions_per_mwd, ds2_year

CH06_MEAT = "companion/ch06/expected/we4_meat.txt"
K_BOLTZ = 1.380649e-23


def meat() -> dict[str, float]:
    return {"v_meat": read_kv(CH06_MEAT, "meat volume per standard element"),
            "rho_u": read_kv(CH06_MEAT, "uranium density in the meat"),
            "rho_meat": read_kv(CH06_MEAT, "meat density (72 wt% U)")}


def phase_split(rho_u: float, rho_meat: float, rho_phase: float, w_u_phase: float,
                rho_al: float) -> dict[str, float]:
    v_phase = rho_u / (w_u_phase * rho_phase)
    m_al = rho_meat - rho_u / w_u_phase
    v_al = m_al / rho_al
    return {"phase": v_phase, "al_mass": m_al, "matrix": v_al,
            "porosity": 1.0 - v_phase - v_al}


def dispersion() -> Report:
    m = meat()
    rho_al = R("materials06.density_Al")
    ph = R("materials24.ualx_phases")
    si = R("materials24.u3si2_phase")
    w_u = R("hrr.meat_composition")
    r = Report()
    r.line("Lesson f-dispersion: what the benchmark meat could be made of")
    r.kv("meat volume per element (Ch 6)", m["v_meat"], ".2f", "cm3")
    r.kv("uranium density (Ch 6)", m["rho_u"], ".4f", "g/cm3")
    r.kv("meat density (Ch 6)", m["rho_meat"], ".4f", "g/cm3")
    r.kv("uranium mass fraction", m["rho_u"] / m["rho_meat"], ".4f")
    rows = []
    for name, rho_p, w_p in (("UAlx (60/40)", ph["rho_UAlx"], ph["w_UAlx"]),
                             ("UAl3", ph["rho_UAl3"], ph["w_UAl3"]),
                             ("U3Si2", si["rho"], si["w_U"])):
        s = phase_split(m["rho_u"], m["rho_meat"], rho_p, w_p, rho_al)
        rows.append([name, rho_p, w_p, s["phase"], s["al_mass"], s["matrix"], s["porosity"]])
    r.table(["fuel phase", "rho", "w_U", "V phase", "Al g", "V Al", "pores"], rows,
            ["", ".2f", ".3f", ".4f", ".4f", ".4f", ".4f"])
    r.line("per cm3 of meat; negative Al mass = impossible with this phase")
    r.kv("a typical as-fabricated porosity", ph["porosity_typ"], ".2f")
    return r


def fission() -> tuple[Report, dict]:
    m = meat()
    y = ds2_year()
    b = int(y["discharge_pct"])
    mwd = ch14_mwd(b)
    fpm = fissions_per_mwd()
    fd = model.fission_density(mwd, fpm, m["v_meat"])
    gas = nuc()["fission_gas_ch24"]
    y_gas = sum(v["cum"] for k, v in gas.items() if isinstance(v, dict) and "cum" in v)
    y_xe = sum(v["cum"] for k, v in gas.items() if k.startswith("Xe"))
    si = R("materials24.u3si2_phase")
    v_p = m["rho_u"] / (si["w_U"] * si["rho"])
    r = Report()
    r.line("Lesson f-fission: fission density and fission gas at discharge")
    r.kv("discharge burnup (DS-II basis)", b, "d", "%")
    r.kv("energy per element at B (Ch 14)", mwd, ".2f", "MWd")
    r.kv("fissions per MWd (Ch 14)", fpm, ".4e")
    r.kv("fissions per element", mwd * fpm, ".4e")
    r.kv("fission density in the meat", fd, ".4e", "1/cm3")
    e = R("hrr.enrichment") / 100.0
    m_u = 1.0 / (e / 235.0439 + (1.0 - e) / 238.0508)
    r.kv("molar mass of the LEU uranium", m_u, ".3f", "g/mol")
    r.kv("U atoms per cm3 of meat", m["rho_u"] / m_u * model.N_A, ".4e")
    r.kv("fraction of U atoms fissioned (FIMA)", fd / (m["rho_u"] / m_u * model.N_A), ".4f")
    r.kv("stable Kr + Xe yield per fission", y_gas, ".4f")
    r.kv("  of which xenon", y_xe, ".4f")
    r.kv("gas atoms per cm3 of meat", fd * y_gas, ".4e")
    r.kv("as gas at 0 C, 1 atm per cm3 meat", model.gas_volume_stp(fd * y_gas), ".2f", "cm3")
    r.kv("silicide particle fraction (comparison)", v_p, ".4f")
    r.kv("fission density in particles", fd / v_p, ".4e", "1/cm3")
    return r, {"fd": fd, "v_p": v_p, "gas": fd * y_gas, "y_gas": y_gas, "mwd": mwd, "b": b}


def swelling(f: dict) -> Report:
    ps = R("materials24.particle_swelling")
    m = meat()
    rho_al = R("materials06.density_Al")
    si = R("materials24.u3si2_phase")
    split = phase_split(m["rho_u"], m["rho_meat"], si["rho"], si["w_U"], rho_al)
    t_meat_mm = 0.51
    gap_mm = R("hrr.water_channel")
    q = R("materials24.qualification_facts")
    r = Report()
    r.line("Lesson f-swelling: meat swelling and channel narrowing at discharge")
    rows = []
    for name, rate in (("U3Si2", ps["U3Si2"]), ("UAlx rate *", ps["UAlx"])):
        dv_p = rate / 100.0 * f["fd"] / f["v_p"] / 1e21
        dv_meat = dv_p * f["v_p"]
        dv_net = max(dv_meat - split["porosity"], 0.0)
        dt_um = model.thickness_increase(dv_meat, t_meat_mm) * 1e3
        rows.append([name, dv_p * 100, dv_meat * 100, dv_net * 100, dt_um,
                     dt_um / (gap_mm * 1e3) * 100])
    r.table(["particle rate", "dV/V part %", "dV/V meat %", "net of pores %",
             "dt plate um", "gap %"], rows, ["", ".2f", ".2f", ".2f", ".1f", ".2f"])
    r.line("* UAlx particle rate on the silicide picture (V_p of U3Si2):")
    r.line("  its particle column belongs to neither fuel; read the meat columns")
    r.kv("porosity of the silicide picture", split["porosity"], ".4f")
    r.kv("water channel (benchmark)", gap_mm, ".2f", "mm")
    r.kv("ORR tests: thickness change up to", q["thickness_change_um"], ".0f", "um")
    r.kv("  at peak burnup", q["burnup_peak_pct"], ".0f", "% U-235")
    # linear scaling of the ORR change to 50 % burnup (rough comparison)
    r.kv("  scaled linearly to 50 %", q["thickness_change_um"] * 50 / q["burnup_peak_pct"], ".0f", "um")
    return r


def blister(f: dict) -> Report:
    gam = R("materials24.al_surface_energy")   # J/m2 (Tyson and Miller, as tabulated)
    bt = R("materials24.blister_tests")
    r = Report()
    r.line("Lesson f-blister: pressure in fission-gas bubbles")
    rows = []
    for d_um in (0.4, 0.8):
        rad = d_um / 2 * 1e-6
        p = model.laplace_pressure(gam, rad)
        n = model.bubble_atoms_equilibrium(gam, rad, 373.15)
        rows.append([d_um, p / 1e6, n])
    r.table(["bubble d um", "2 gamma/r MPa", "atoms at 100 C"], rows, [".1f", ".2f", ".3e"])
    r.kv("surface energy gamma (register)", gam, ".2f", "J/m2")
    # all gas in 0.4 um equilibrium bubbles: volume fraction of the meat
    v_b = 4.0 / 3.0 * math.pi * (0.2e-4) ** 3        # cm3
    nb = f["gas"] / rows[0][2]
    r.kv("0.4 um bubbles needed per cm3", nb, ".3e")
    r.kv("their volume fraction of the meat", nb * v_b, ".3f")
    n_m3 = f["gas"] * 1e6
    for frac in (0.01, 0.05):
        p = model.ideal_gas_pressure(n_m3, 373.15, frac)
        r.kv(f"all gas in {frac*100:.0f} % of the meat at 100 C", p / 1e6, ".0f", "MPa")
    r.kv("ratio of p at 820 K to 373 K (fixed V)", 820.0 / 373.15, ".3f")
    em = R("materials24.al_vacancy_eV")["migration"]
    r.kv("vacancy jump-rate ratio 820 K / 373 K",
         math.exp(-em / (model.K_B * 820.0)) / math.exp(-em / (model.K_B * 373.15)), ".3e")
    r.kv("blister tests, U3Si2 plates", f"{bt['u3si2_K'][0]}-{bt['u3si2_K'][1]} K")
    r.kv("clad solidus (NUREG-1313)", R("materials24.clad_solidus_K"), ".0f", "K")
    return r


if __name__ == "__main__":
    dispersion().save("companion/ch24/expected/l_dispersion.txt")
    rep, f = fission()
    rep.save("companion/ch24/expected/l_fission.txt")
    swelling(f).save("companion/ch24/expected/l_swelling.txt")
    blister(f).save("companion/ch24/expected/l_blister.txt")
