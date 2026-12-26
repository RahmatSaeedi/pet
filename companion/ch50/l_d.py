r"""Lessons d: the oxide film and its solubility (d), the pit (d2),
Faraday's law (d3), oxide growth against pH and the Pilling-Bedworth check (d4).
Outputs expected/l_d_*.txt"""
from __future__ import annotations

import math

import common as c
from common import m, Report

MIL_UM = 25.4
GIB = m.al_logk(c.SPEC, "gibbsite", 25.0)
AMO = m.al_logk(c.SPEC, "amorphous", 25.0)


def film():
    r = Report()
    r.line("Lesson d: solubility of aluminium hydroxide, five dissolved species")
    r.line("log10 of the constants s_n (gibbsite, 25 C): " + "  ".join(f"{x:.2f}" for x in GIB))
    r.line("pH    gibbsite mol/L   ug/L Al    fresh amorphous mol/L   ug/L Al")
    rows = {}
    for pH in (4.0, 4.5, 5.0, 5.5, 5.7, 6.0, 6.5, 7.0, 8.0, 9.0, 10.0):
        g, a = sum(m.al_solubility(pH, GIB)), sum(m.al_solubility(pH, AMO))
        rows[pH] = (g, a)
        r.line(f"{pH:4.1f}  {g:12.3e}  {g * c.M_AL * 1e6:10.3f}   {a:12.3e}  {a * c.M_AL * 1e6:12.1f}")
    r.line("species at pH 4, 6, 9 (gibbsite):")
    for pH in (4.0, 6.0, 9.0):
        r.line(f"  {pH:3.0f}: " + " ".join(f"{k[2:]} {v:.1e}" for k, v in zip(m.AL_KEYS, m.al_solubility(pH, GIB))))
    pmin, smin = m.al_minimum(GIB)
    pa, sa = m.al_minimum(AMO)
    r.kv("minimum, gibbsite", f"pH {pmin:.3f}, {smin:.3e} mol/L, {smin * c.M_AL * 1e6:.3f} ug/L")
    r.kv("minimum, amorphous", f"pH {pa:.3f}, {sa:.3e} mol/L, {sa * c.M_AL * 1e6:.1f} ug/L")
    r.kv("ratio of the two solids", sa / smin, ".0f")
    g38 = m.al_logk(c.SPEC, "gibbsite", c.T_POOL)
    p38, s38 = m.al_minimum(g38)
    r.kv("minimum at 38 C, gibbsite", f"pH {p38:.3f}, {s38:.3e} mol/L")
    lo, hi = m.al_window(c.AL_LEVEL, GIB)
    r.kv("gibbsite below the drawing level 1e-6 mol/L", f"pH {lo:.3f} to {hi:.3f}")
    r.kv("  width", hi - lo, ".3f")
    r.save(c.out("l_d_film"))
    return dict(pmin=pmin, smin=smin, lo=lo, hi=hi, rows=rows, pa=pa, sa=sa)


def pit():
    r = Report()
    r.line("Lesson d2: a pit whose current must come through the water")
    dV = c.PIT["dV_V"]
    a = c.M_AL / (3.0 * c.F * c.RHO_AL)
    r.kv("aluminium lost per coulomb M/(3 F rho)", a, ".3e", "cm3/C")
    r.kv("voltage across the water", dV, ".2f", "V")
    r.line("kappa uS/cm   days   depth um")
    rows = {}
    for k_uS, d in ((1.0, 450), (2.5, 30), (2.5, 100), (2.5, 450), (20.0, 450), (200.0, 45), (200.0, 450)):
        x = m.pit_radius_cm(d * 86400.0, k_uS * 1e-6, dV, c.M_AL, 3, c.RHO_AL, c.F) * 1e4
        rows[(k_uS, d)] = x
        r.line(f"{k_uS:8.1f}   {d:5d}   {x:8.1f}")
    rr = rows[(2.5, 450)] * 1e-4
    I = 2.0 * math.pi * 2.5e-6 * rr * dV
    r.kv("current at 450 d, 2.5 uS/cm", I * 1e6, ".4f", "uA")
    r.kv("mean current density on the pit wall", I / (2 * math.pi * rr ** 2) * 1e6, ".1f", "uA/cm2")
    lim = 4.0 * c.F * c.diff_m2_s("O2") * 1e4 * c.PIT["O2_mol_cm3"] / c.PIT["delta_cm"]
    r.kv("largest oxygen current through a still layer of 0.5 mm", lim * 1e6, ".1f", "uA/cm2")
    A = I / lim
    r.kv("cathode area for that current", A * 100.0, ".3f", "mm2")
    r.kv("  as the side of a square", math.sqrt(A) * 10.0, ".2f", "mm")
    r.line()
    co2, h, pH, hco3, oh = c.co2_water(25.0)
    cl = c.PIT["Cl_bulk_ueq_L"] * 1e-6
    eq = {"HCO3": hco3, "Cl": cl, "OH": oh}
    t_cl = m.transport_number(eq, c.LAM, "Cl", ("HCO3", "Cl", "OH"))
    r.line("who carries the anion current into the pit (0.5 ueq/L chloride in CO2 water)")
    r.kv("chloride share of the anion current", t_cl, ".4f")
    r.kv("chloride share of the anion equivalents", cl / sum(eq.values()), ".4f")
    # hemisphere: chloride drawn in by its share of the TOTAL current, leaving by diffusion
    share = c.LAM["Cl"] * cl * 1e-3 / 2.5e-6
    r.kv("chloride share of the total current, 2.5 uS/cm", share, ".4f")
    dcl = share * 2.5e-6 * dV / (c.F * c.diff_m2_s("Cl") * 1e4)            # mol/cm3
    r.kv("extra chloride at the pit mouth, 2.5 uS/cm", dcl * 1e9, ".1f", "umol/L")
    r.kv("  over the bulk value", dcl * 1e3 / cl, ".0f")
    r.save(c.out("l_d_pit"))
    return dict(t_cl=t_cl, share=share, rows=rows, area_mm2=A * 100.0, lim=lim)


def faraday():
    r = Report()
    F, M, rho = c.F, c.M_AL, c.RHO_AL
    r.line("Lesson d3: Faraday's law for aluminium (A-985)")
    r.kv("molar mass Al (book data)", M, ".4f", "g/mol")
    r.kv("density Al (book data)", rho, ".3f", "g/cm3")
    p1 = m.penetration_cm_per_s(1e-6, M, 3, rho, F)
    year = 365.25 * 86400.0
    r.kv("1 uA/cm2 -> penetration", p1 * year * 1e4, ".4f", "um/year")
    r.line()
    r.line("j uA/cm2   um/year   years to eat the 0.38 mm clad")
    clad_um = c.CLAD_MM * 1e3
    for j in (0.01, 0.1, 1.0, 10.0, 100.0):
        pu = p1 * j * year * 1e4
        r.line(f"{j:8.2f}  {pu:9.3f}   {clad_um / pu:12.1f}")
    r.line()
    r.line("area effect: the same charge through a smaller area")
    j0 = c.COR["j_uniform_uA_cm2"]
    for f in (1.0, 1e-2, 1e-4):
        pu = p1 * j0 / f * year * 1e4
        r.line(f"anodic area fraction {f:7.0e}: local j {j0 / f:9.1f} uA/cm2 -> {pu:10.2f} um/year")
    r.line()
    A_pl = 2.0 * c.MEAT_W_M * c.H_ACTIVE_M          # both faces of the meat strip, m2
    A_tot = c.N_PLATES * A_pl
    r.line("a uniform j over the whole core (meat strip only: lower bound on area)")
    r.kv("plates (21 x 23 + 4 x 17)", c.N_PLATES, ".0f")
    r.kv("area of one plate, two faces of the meat strip", A_pl, ".4f", "m2")
    r.kv("total area", A_tot, ".2f", "m2")
    I = j0 * 1e-6 * A_tot * 1e4
    r.kv("uniform j", j0, ".2f", "uA/cm2")
    r.kv("total corrosion current", I * 1e3, ".2f", "mA")
    eq_d = m.eq_rate_per_s(I, F) * 86400.0
    mol_d = eq_d / 3.0
    r.kv("equivalents per day", eq_d, ".4f", "eq/d")
    r.kv("moles of Al per day", mol_d, ".4f", "mol/d")
    r.kv("mass of Al per day", mol_d * M, ".4f", "g/d")
    r.kv("penetration", p1 * j0 * year * 1e4, ".3f", "um/year")
    r.line()
    r.line("if the charge were carried by a +1 ion (z = 1) the same current gives")
    r.kv("  equivalents per day (unchanged)", eq_d, ".4f", "eq/d")
    r.kv("  mass rate per z = 1 of molar mass 26.98", m.mass_rate_g_s(I, M, 1, F) * 86400.0, ".4f", "g/d")
    r.save(c.out("l_d_faraday"))
    return dict(p1=p1, A_tot=A_tot, eq_d=eq_d, mol_d=mol_d, I=I, mass_d=mol_d * M)


def oxide():
    r = Report()
    r.line("Lesson d4: oxide growth against pH (Chapter 24 rows, read by name) and the")
    r.line("Pilling-Bedworth check of the retained fraction")
    g = c.GRIESS["value"]
    gf = c.GRIESS_FACTS["value"]
    a_lo, a_hi = g["a_mil"]
    p, bK = g["p"], g["b_K"]
    r.kv("Griess a, pH 5.0 (mil)", a_lo, ".0f")
    r.kv("Griess a, pH 5.7-7.0 (mil)", a_hi, ".0f")
    r.kv("ratio of the two prefactors", a_hi / a_lo, ".3f")
    r.kv("time exponent p, activation temperature b", f"{p}, {bK:.0f} K")
    r.line()
    r.line("illustration (an EXTRAPOLATION: Chapter 24 prints the validity ranges)")
    Ts = 55.0 + 273.15
    r.line("t h    oxide pH 5.0 um    oxide pH 5.7-7.0 um    penetration um (pH 5.7-7)")
    for t in (100.0, 1000.0, 10000.0):
        xs = [a * t ** p * math.exp(-bK / Ts) * MIL_UM for a in (a_lo, a_hi)]
        r.line(f"{t:7.0f}  {xs[0]:12.3f}  {xs[1]:19.3f}  {xs[1] / gf['oxide_per_penetration']:22.3f}")
    r.line("surface temperature used: 55 C (classroom value; Chapter 24 has the range)")
    r.line()
    r.line("corrosion current density this penetration would mean (lesson d3)")
    p1 = m.penetration_cm_per_s(1e-6, c.M_AL, 3, c.RHO_AL, c.F) * 365.25 * 86400.0 * 1e4
    r.kv("penetration per 1 uA/cm2", p1, ".3f", "um/a")
    r.line("t h    mean penetration rate um/a    equivalent j uA/cm2    j / A-985")
    for t in (1000.0, 10000.0):
        pen = a_hi * t ** p * math.exp(-bK / Ts) * MIL_UM / gf["oxide_per_penetration"]
        rate = pen / (t / (365.25 * 24.0))
        jj = rate / p1
        r.line(f"{t:6.0f}  {rate:18.2f}  {jj:20.2f}  {jj / c.COR['j_uniform_uA_cm2']:12.1f}")
    r.line("(an EXTRAPOLATION, as above; not the pool's heat flux or velocity)")
    r.line()
    M_boe = c.M_AL + 2.0 * c.M_O + c.M_H                # AlOOH
    pbr = m.pilling_bedworth(M_boe, gf["rho_boehmite"], c.M_AL, c.RHO_AL)
    r.kv("M(AlOOH) from the book atomic weights", M_boe, ".3f", "g/mol")
    r.kv("Pilling-Bedworth ratio, boehmite", pbr, ".3f")
    r.kv("retained fraction (Chapter 24, Griess)", gf["retained_fraction"], ".2f")
    r.kv("oxide per penetration if all retained", pbr, ".3f")
    r.kv("PBR x retained fraction", pbr * gf["retained_fraction"], ".3f")
    r.kv("Chapter 24 measured thickness/penetration", gf["oxide_per_penetration"], ".2f")
    M_al2o3 = 2.0 * c.M_AL + 3.0 * c.M_O
    r.kv("for reference: PBR of Al2O3 (3.95 g/cm3 recalled)", m.pilling_bedworth(M_al2o3, 3.95, c.M_AL, c.RHO_AL, 2.0), ".3f")
    r.save(c.out("l_d_oxide"))
    return dict(pbr=pbr, ratio=a_hi / a_lo)


def griess_gap():
    """Lesson d5: the 2.709 between the two Griess prefactors, and what an equilibrium
    (solubility) model can and cannot say about it."""
    r = Report()
    g = c.GRIESS["value"]
    ratio = g["a_mil"][1] / g["a_mil"][0]
    r.line("Lesson d5: the pH step of the Griess prefactor against the solubility model")
    r.kv("prefactor ratio a(5.7-7.0) / a(5.0)", ratio, ".3f")
    r.kv("net oxide at pH 5.0 relative to pH 5.7-7", 1.0 / ratio, ".4f")
    loss = 1.0 - 1.0 / ratio
    r.kv("loss needed at pH 5.0 (none at 5.7-7)", loss, ".4f")
    l0 = 1.0 - c.GRIESS_FACTS["value"]["retained_fraction"]
    r.kv("the book's own loss at 5.7-7 (1 - retained)", l0, ".2f")
    loss2 = 1.0 - (1.0 - l0) / ratio
    r.kv("loss needed at pH 5.0 if 5.7-7 already loses l0", loss2, ".4f")
    v_lo, v_hi = g["v_valid_m_s"]
    r.kv("Griess velocity range", f"{v_lo} to {v_hi}", "", "m/s")
    r.kv("core channel velocity (Chapter 20 hand-over)", c.V_CHANNEL, ".3f", "m/s")
    r.kv("channel velocity / lower end of the range", c.V_CHANNEL / v_lo, ".3f")
    r.line()
    s50 = sum(m.al_solubility(5.0, GIB))
    s57 = sum(m.al_solubility(5.7, GIB))
    smin = m.al_minimum(GIB)[1]
    r.kv("model solubility at pH 5.0", s50, ".3e", "mol/L")
    r.kv("model solubility at pH 5.7", s57, ".3e", "mol/L")
    r.kv("ratio 5.0 / 5.7 (direction: more soluble at 5.0)", s50 / s57, ".1f")
    r.line()
    mol_d = c.corrosion_budget()["mol_d"]
    need = loss * mol_d
    Qd = c.Q_LOOP * 86400.0 * 1e3                   # litres per day through the loop
    r.kv("aluminium oxidised per day (lesson d3)", mol_d, ".5f", "mol/d")
    r.kv("dissolution needed at pH 5.0", need, ".5f", "mol/d")
    r.kv("loop water per day", Qd, ".3e", "L/d")
    for nm, S in (("pH 5.0", s50), ("pH 5.7", s57)):
        r.kv(f"water carries away at saturation, {nm}", Qd * S, ".4f", "mol/d")
    r.kv("capacity / need at pH 5.0", Qd * s50 / need, ".0f")
    r.kv("capacity / need at pH 5.7 (if the same loss were asked)", Qd * s57 / need, ".1f")
    A = c.corrosion_budget()["A"]
    r.kv("flux per unit area that the need implies", need / 86400.0 / A, ".3e", "mol/(m2 s)")
    r.line()
    r.line("pH 5.7 reading: capacity per day against oxide made per day")
    r.kv("capacity / oxide made at pH 5.7", Qd * s57 / mol_d, ".1f")
    r.save(c.out("l_d_griess"))
    return dict(ratio=ratio, loss=loss)


if __name__ == "__main__":
    film()
    pit()
    faraday()
    oxide()
    griess_gap()
