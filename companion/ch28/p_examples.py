"""Worked examples WE 28-1 ... 28-9 (hand results checked here).
Outputs: expected/we1.txt ... we9.txt"""
from __future__ import annotations

import math

import common  # noqa: F401
from common import data, model as m, Report

RHO = common.RHO_CU  # g/cm3, register materials28
from homayoun.chapters import load
import p_yield as y

B0 = data.reg("cyclotron28.b0_centre_T")
SAVE = "companion/ch28/expected/"


def we1() -> None:
    r = Report()
    r.line("WE 28-1: frequency and radius vs energy (proton, B = 1.2 T)")
    rows = []
    for t in (2.0, 9.0, 18.0):
        g = m.gamma(t)
        rows.append([t, g, m.f_cyclotron(B0, t) / 1e6,
                     m.radius(t, B0), m.radius_at_t(t, B0, m.MP)])
    r.table(["T MeV", "gamma", "f MHz fixed B", "r fixed B m",
             "r isochr. m"], rows, [".0f", ".5f", ".3f", ".4f", ".4f"])
    r.kv("f(18)/f(2) in a fixed field", m.f_cyclotron(B0, 18.0) /
         m.f_cyclotron(B0, 2.0), ".5f")
    r.kv("B needed at 18 MeV for f(0)", B0 * m.gamma(18.0), ".4f", "T")
    r.kv("f(18)/f0 in a fixed field (f0 = f at T -> 0)",
         m.f_cyclotron(B0, 18.0) / m.f_cyclotron(B0, 0.0), ".5f")
    r.line()
    r.line("Step 3 by hand, T = 18 MeV (proton)")
    r.kv("T + 2 m_p c2", 18.0 + 2 * m.MP, ".3f", "MeV")
    r.kv("pc = sqrt(T (T + 2 m_p c2))", m.pc(18.0), ".2f", "MeV")
    r.kv("beta", m.beta(18.0), ".4f")
    r.line()
    r.line("Proton and H-minus are different masses (m_H- c2 = "
           f"{m.MHM:.3f} MeV)")
    r.kv("R0 = c/omega0, proton", m.R0(B0, m.MP), ".4f", "m")
    r.kv("R0 = c/omega0, H-minus", m.R0(B0, m.MHM), ".4f", "m")
    r.kv("r(18) = beta R0, proton", m.radius_at_t(18.0, B0, m.MP), ".4f", "m")
    r.kv("r(18) = beta R0, H-minus", m.radius_at_t(18.0, B0, m.MHM),
         ".4f", "m")
    f_rev = m.f_cyclotron(B0, 0.0, m.MHM) / 1e6
    r.kv("f_rev, H-minus (isochronous, any energy)", f_rev, ".3f", "MHz")
    r.kv("RF frequency, h = 4", 4 * f_rev, ".2f", "MHz")
    r.save(SAVE + "we1.txt")


def we2() -> None:
    r = Report()
    r.line("WE 28-2: proton range from PSTAR")
    ew, sw, rw = m.pstar("water")
    ec, sc, rc = m.pstar("copper")
    r.kv("water R(18)", rw[ew.index(18.0)], ".4f", "g/cm2")
    r.kv("water R(16)", rw[ew.index(16.0)], ".4f", "g/cm2")
    r.kv("water R(18) - R(16)", rw[ew.index(18.0)] - rw[ew.index(16.0)],
         ".4f", "g/cm2")
    r.kv("= thickness for 18 -> 16 MeV", (rw[ew.index(18.0)] -
         rw[ew.index(16.0)]) * 10, ".2f", "mm water")
    r.kv("copper R(18)", rc[ec.index(18.0)], ".4f", "g/cm2")
    r.kv("copper R(18) in mm", rc[ec.index(18.0)] / RHO * 10, ".3f", "mm")
    f = m.s_of("copper", "pstar")
    for um in (25.0, 50.0, 100.0):
        e = m.energy_after(18.0, um * 1e-4 * RHO, f)
        r.kv(f"energy after {um:.0f} um copper", e, ".3f", "MeV")
        one, full = f(18.0) * um * 1e-4 * RHO, 18.0 - e
        r.kv("  one step S(18) rho x, MeV", one, ".4f")
        r.kv("  program loss, MeV", full, ".4f")
        r.kv("  one step against the program", (one / full - 1) * 100,
             "+.1f", "%")
    r.kv("thickness that stops 18 MeV (CSDA)", rc[ec.index(18.0)] / RHO *
         1e4, ".0f", "um")
    r.save(SAVE + "we2.txt")


def we3() -> None:
    r = Report()
    r.line("WE 28-3: F-18 saturation and EOB yield by integration")
    tab = y.table("O18")
    sw = m.s_of("water", "pstar")
    rows = []
    for k in range(3, 19):
        sg = m.interp(float(k), *tab)
        rows.append([k, sg, sw(float(k)), sg / sw(float(k))])
    r.table(["E MeV", "sigma mb", "S MeVcm2/g", "sigma/S"], rows,
            [".0f", ".1f", ".2f", ".3f"])
    trap = sum(0.5 * (a[3] + b[3]) for a, b in zip(rows[:-1], rows[1:]))
    n = m.NA * 0.98 / m.MATERIALS["water"]["A"]
    r.kv("trapezoid, 1 MeV, mb g/cm2", trap, ".2f")
    r.kv("O-18 nuclei per gram", n, ".4e")
    r.kv("Y per proton, 1 MeV grid", n * trap * 1e-27, ".4e")
    yv = y.y_per_proton("O18", 18.0, 3.0)
    rows = []
    for st in (3.0, 1.0, 0.5, 0.1, 0.01):
        v = m.thick_yield(tab, 18.0, 3.0, sw, 0.98,
                          m.MATERIALS["water"]["A"], step=st)
        rows.append([st, v, (v / yv - 1) * 100])
    r.table(["step MeV", "Y per proton", "diff % (base step 0.01)"], rows,
            [".2f", ".4e", "+.2f"])
    r.kv("protons per atom, 1/Y", 1 / yv, ".0f")
    r.kv("energy of the largest sigma in the table",
         tab[0][max(range(len(tab[1])), key=lambda i: tab[1][i])], ".2f",
         "MeV")
    r.kv("largest sigma", max(tab[1]), ".0f", "mb")
    i = 50e-6
    th = data.half_life("F-18", "s")
    r.kv("saturation per uA", m.sat_activity(yv, 1e-6) / 1e9, ".3f", "GBq")
    r.kv("saturation at 50 uA", m.sat_activity(yv, i) / 1e9, ".1f", "GBq")
    for tm in (10, 30, 60, 120):
        r.kv(f"EOB at 50 uA, {tm} min", m.eob_activity(
            yv, i, tm * 60.0, th) / 1e9, ".1f", "GBq")
    r.save(SAVE + "we3.txt")


def we4() -> None:
    r = Report()
    r.line("WE 28-4: beam power and beam power flux on the foil")
    for i, t in ((50.0, 18.0), (50.0, 17.6), (20.0, 12.0)):
        r.kv(f"P at {i:.0f} uA, {t} MeV", m.beam_power(i * 1e-6, t), ".1f",
             "W")
    for d in (6.0, 10.0, 14.0):
        a = math.pi * (d / 20) ** 2
        r.kv(f"flux, spot {d:.0f} mm", 900.0 / a, ".0f", "W/cm2")
    sc = m.s_of("copper", "pstar")
    de = 18.0 - m.energy_after(18.0, RHO * 25e-4, sc)
    a = math.pi * 0.5 ** 2
    r.kv("foil: energy lost", de, ".3f", "MeV")
    r.kv("foil: power", m.beam_power(50e-6, de), ".1f", "W")
    r.kv("foil: flux", m.beam_power(50e-6, de) / a, ".1f", "W/cm2")
    r.kv("water target behind: power", 900.0 - m.beam_power(50e-6, de),
         ".0f", "W")
    r.save(SAVE + "we4.txt")


def we5() -> None:
    r = Report()
    r.line("WE 28-5: extraction energy vs stripping radius")
    for rr in (0.470, 0.490, 0.500):
        t = m.t_at_radius(rr, B0, m.MHM)
        bm = m.b_isochronous(rr, B0, m.MHM)
        r.kv(f"T at r = {rr:.3f} m", t, ".3f", "MeV")
        r.kv(f"  mean field there", bm, ".4f", "T")
    r.kv("R0", m.R0(B0, m.MHM), ".4f", "m")
    r0 = m.R0(B0, m.MHM)

    def dtdr(rr: float) -> float:          # keV/mm = MeV/m
        bt = rr / r0
        return m.MHM * bt * (1.0 - bt * bt) ** -1.5 / r0

    for rr in (0.49, m.radius_at_t(18.0, B0, m.MHM)):
        r.kv(f"dT/dr = mc2 beta gamma^3/R0 at r = {rr:.4f} m", dtdr(rr),
             ".2f", "keV/mm")
        r.kv(f"  first-order shift for -1 MeV with that slope",
             1e3 / dtdr(rr), ".2f", "mm")
    r18 = m.radius_at_t(18.0, B0, m.MHM)
    r17 = m.radius_at_t(17.0, B0, m.MHM)
    r.kv("r(18)", r18, ".5f", "m")
    r.kv("r(17)", r17, ".5f", "m")
    r.kv("exact shift r(18) - r(17)", (r18 - r17) * 1e3, ".2f", "mm")
    r.save(SAVE + "we5.txt")


def we6() -> None:
    r = Report()
    r.line("WE 28-6: beam minutes of the exercise day, two foils")
    o, ni, zn = y.TARGETS["O18"], y.TARGETS["Ni64"], y.TARGETS["Zn68"]
    yo = y.y_per_proton("O18", m.energy_after(
        18.0, RHO * 25e-4, m.s_of("copper", "pstar")), 3.0)
    t_f = data.half_life("F-18", "s")
    sat50 = m.sat_activity(yo, 50e-6) / 1e9
    n_pat, times, a_inj, eta, one, two = load(1, "we2_batches").solve()
    need = [("one batch", one[0][4]), ("batch 1 of 2", two[0][4]),
            ("batch 2 of 2", two[1][4])]
    for name, a in need:
        t = -t_f * math.log2(1 - a / sat50)
        r.kv(f"F-18 {name}: A_EOB {a:.1f} GBq, 50 uA", t / 60, ".1f",
             "min")
    r.kv("A_sat of the water target at 50 uA", sat50, ".1f", "GBq")
    a_reg = load(1, "we4_overfill").solve()[-1]
    t_reg = -t_f * math.log2(1 - a_reg / sat50)
    r.kv(f"F-18 regional batch (Ch 1): A_EOB {a_reg:.1f} GBq, 50 uA",
         t_reg / 60, ".1f", "min")
    t_lin = a_reg / sat50 * t_f / math.log(2.0)
    r.kv("  linear estimate (A/A_sat) T_half/ln 2", t_lin / 60, ".1f", "min")
    r.kv("  linear against exact", (t_lin / t_reg - 1) * 100, "+.1f", "%")
    r.line()
    for nm, key, req in (("Cu-64", "Ni64", "cyclotron28.cu64_run_eob_GBq"),
                         ("Ga-68", "Zn68", "cyclotron28.ga68_run_eob_GBq")):
        yy = y.y_per_proton(key, *y.TARGETS[key][5])
        th = data.half_life(y.TARGETS[key][3], "s")
        sat = m.sat_activity(yy, 20e-6) / 1e9
        a = data.reg(req)
        t = -th * math.log2(1 - a / sat)
        r.kv(f"{nm}: A_sat at 20 uA", sat, ".1f", "GBq")
        r.kv(f"{nm}: time for {a} GBq at EOB", t / 60, ".1f", "min")
    r.line()
    r.line("Ion current with eq-ch28-share: F1 = q1 / (1 - (1-q1)(1-q2))")
    p_s, a2 = 0.99, 0.50                    # teaching values of lesson e-dual
    q2 = a2 * p_s
    ratio = 50.0 / 20.0                     # required F1 / F2
    q1 = ratio * q2 / (1.0 + ratio * q2)    # from F1/F2 = q1/((1-q1) q2)
    for name, qq1 in (("equal overlaps a1 = a2 = 0.50", a2 * p_s),
                      ("overlaps that give 50 : 20", q1)):
        den = 1.0 - (1.0 - qq1) * (1.0 - q2)
        f1, f2 = qq1 / den, (1.0 - qq1) * q2 / den
        r.line(name)
        r.kv("  q1 = a1 P", qq1, ".4f")
        r.kv("  q2 = a2 P", q2, ".4f")
        r.kv("  F1", f1, ".4f")
        r.kv("  F2", f2, ".4f")
        r.kv("  I_src = 50 uA / F1", 50.0 / f1, ".1f", "uA")
        r.kv("  beam 2 then gets F2 I_src", f2 * 50.0 / f1, ".1f", "uA")
    r.kv("  a1 that gives 50 : 20", q1 / p_s, ".4f")
    r.kv("sum of the currents, 50 + 20", 70.0, ".0f", "uA")
    r.save(SAVE + "we6.txt")


def we7() -> None:
    r = Report()
    r.line("WE 28-7: Bethe for a metal with no PSTAR table (nickel)")
    r.line("ratio = PSTAR / Bethe of the neighbours, interpolated in Z")
    rows = []
    for t in (6.0, 9.0, 12.0):
        rf, rc = m.shell_ratio("iron", t), m.shell_ratio("copper", t)
        rn = m.shell_ratio_z("nickel", t)
        b = m.bethe(t, "nickel")
        rows.append([t, rf, rc, rn, b, rn * b, m.s_shell("nickel")(t)])
    r.table(["T MeV", "ratio Fe", "ratio Cu", "ratio Ni", "Bethe Ni",
             "S Ni", "Cu route"], rows,
            [".0f", ".4f", ".4f", ".4f", ".2f", ".2f", ".2f"])
    r.kv("Z weights for Ni (Fe 26, Cu 29)", 2.0 / 3.0, ".4f",
         "of the copper ratio")
    r.line()
    r.line("Leave one out: copper predicted from iron and germanium")
    rows = []
    ec, sc, _ = m.pstar("copper")
    for t in (3.0, 6.0, 9.0, 12.0, 18.0):
        pred = m.shell_ratio_z("copper", t, ("iron", "germanium")) * \
            m.bethe(t, "copper")
        tab = m.interp(t, ec, sc)
        rows.append([t, tab, pred, (pred / tab - 1) * 100])
    r.table(["T MeV", "PSTAR Cu", "predicted", "diff % (base PSTAR)"], rows,
            [".0f", ".2f", ".2f", "+.2f"])
    r.line()
    r.line("Zinc and yttrium: interpolated against the copper route")
    rows = []
    for t in (6.0, 9.0, 12.0):
        rows.append([t, m.s_metal("zinc")(t), m.s_shell("zinc")(t),
                     m.s_metal("yttrium")(t), m.s_shell("yttrium")(t),
                     (m.s_shell("yttrium")(t) / m.s_metal("yttrium")(t)
                      - 1) * 100])
    r.table(["T MeV", "S Zn", "Cu route Zn", "S Y", "Cu route Y",
             "Y: Cu route %"], rows,
            [".0f", ".2f", ".2f", ".2f", ".2f", "+.2f"])
    r.save(SAVE + "we7.txt")


def we8() -> None:
    r = Report()
    r.line("WE 28-8: solid targets, windows of Chapter 3")
    rows = []
    for nm in ("Ni64", "Zn68", "Y89"):
        yy = y.y_per_proton(nm, *y.TARGETS[nm][5])
        yb = y.y_per_proton(nm, *y.TARGETS[nm][5], "bethe")
        th = data.half_life(y.TARGETS[nm][3], "s")
        sat = m.sat_activity(yy, 20e-6) / 1e9
        rows.append([nm, yy, sat, m.eob_activity(yy, 20e-6,
                     y.TARGETS[nm][7] * 3600.0, th) / 1e9,
                     (yb / yy - 1) * 100])
    r.table(["target", "Y/proton", "A_sat 20uA", "A_EOB GBq",
             "Bethe diff %"], rows, ["s", ".4e", ".1f", ".2f", "+.1f"])
    r.line()
    r.line("Ni-64(p,n), 12 -> 9 MeV: the integrand by hand")
    tab = y.table("Ni64")
    s_ni = y.stop("nickel")
    rows = []
    for e in (9.0, 10.0, 11.0, 12.0):
        sg = m.interp(e, *tab)
        rows.append([e, sg, s_ni(e), sg / s_ni(e)])
    r.table(["E MeV", "sigma mb", "S MeVcm2/g", "sigma/S"], rows,
            [".0f", ".1f", ".2f", ".2f"])
    trap = sum(0.5 * (a[3] + b[3]) for a, b in zip(rows[:-1], rows[1:]))
    r.kv("trapezoid, 1 MeV, mb g/cm2", trap, ".2f")
    for nm in ("Ni64", "Zn68", "Y89"):
        integ = m.yield_integral(y.table(nm), *y.TARGETS[nm][5],
                                 y.stop(y.TARGETS[nm][1]))
        r.kv(f"{nm}: integral sigma/S, step 0.01, mb g/cm2", integ, ".2f")
    r.line()
    th_ni = y.TARGETS["Ni64"][4]
    a_nat = m.MATERIALS["nickel"]["A"]
    m64 = 64.0
    a_rest = (a_nat - 0.009256 * m64) / (1.0 - 0.009256)
    a_enr = th_ni * m64 + (1.0 - th_ni) * a_rest
    r.kv("natural Ni molar mass (CIAAW)", a_nat, ".2f", "g/mol")
    r.kv("enriched Ni molar mass (0.95 Ni-64, mass numbers)", a_enr, ".2f",
         "g/mol")
    r.kv("N_A theta / A_nat (the factor used)", m.NA * th_ni / a_nat,
         ".3e", "1/g")
    r.kv("Ni-64 atoms per gram of the enriched metal",
         m.NA * th_ni / a_enr, ".3e", "1/g")
    r.kv("Y = (N_A theta/A) integral, A_nat both factors",
         m.NA * th_ni / a_nat * m.yield_integral(
             y.table("Ni64"), 12.0, 9.0, s_ni) * 1e-27, ".4e")
    r.save(SAVE + "we8.txt")


def we9() -> None:
    r = Report()
    r.line("WE 28-9: three foil thicknesses (energy, power, activity)")
    sc = m.s_of("copper", "pstar")
    rows = []
    for um in (15.0, 25.0, 50.0):
        x = um * 1e-4 * RHO
        e = m.energy_after(18.0, x, sc)
        yy = y.y_per_proton("O18", e, 3.0)
        a = m.eob_activity(yy, 50e-6, 3600.0,
                           data.half_life("F-18", "s")) / 1e9
        rows.append([um, e, m.beam_power(50e-6, 18.0 - e), a])
    r.table(["foil um", "E after MeV", "P in foil W", "A_EOB 1h GBq"], rows,
            [".0f", ".3f", ".1f", ".1f"])
    r.line()
    r.line("By hand for 25 um: one step with S(18), then the midpoint step")
    x = 25e-4 * RHO
    r.kv("rho x", x * 1e3, ".2f", "mg/cm2")
    r.kv("S(18) copper PSTAR", sc(18.0), ".2f", "MeV cm2/g")
    r.kv("first-order loss S(18) rho x", sc(18.0) * x, ".4f", "MeV")
    r.kv("midpoint loss", 18.0 - m.energy_after(18.0, x, sc), ".4f", "MeV")
    r.kv("foil power 50 uA x loss", m.beam_power(
        50e-6, 18.0 - m.energy_after(18.0, x, sc)), ".1f", "W")
    r.kv("foil flux, 10 mm uniform spot", m.beam_power(
        50e-6, 18.0 - m.energy_after(18.0, x, sc)) / (math.pi * 0.25),
        ".2f", "W/cm2")
    r.save(SAVE + "we9.txt")


def we10() -> None:
    r = Report()
    r.line("WE 28-10: yield, power and dT/dr versus extraction energy")
    y18 = y.y_per_proton("O18", 18.0, 3.0)
    rows = []
    for e in (10.0, 12.0, 14.0, 16.0, 17.6, 18.0):
        yy = y.y_per_proton("O18", e, 3.0)
        rows.append([e, yy, yy / y18, m.beam_power(50e-6, e),
                     m.radius_at_t(e, B0, m.MHM)])
    r.table(["E_in MeV", "Y per p", "Y/Y(18)", "P at 50 uA W",
             "r_strip m"], rows, [".1f", ".4e", ".4f", ".0f", ".4f"])
    ya = y.y_per_proton("O18", 17.0, 3.0)
    yb = y.y_per_proton("O18", 18.0, 3.0)
    r.kv("marginal dY/Y per MeV, 17 -> 18", (yb - ya) / yb * 100, ".3f", "%")
    r.kv("marginal power per MeV (50 uA)", m.beam_power(50e-6, 1.0), ".1f",
         "W")
    r.save(SAVE + "we10.txt")


def we11() -> None:
    r = Report()
    r.line("WE 28-11: vertical tune nu_z^2 and the flutter amplitude")
    rows = []
    for t in (2.0, 6.0, 10.0, 14.0, 18.0):
        g = m.gamma(t, m.MHM)
        need = math.sqrt(g * g - 1.0)
        rows.append([t, g, g * g - 1.0, need, m.nu_z2(g, 0.30),
                     math.sqrt(max(m.nu_z2(g, 0.30), 0.0))])
    r.table(["T MeV", "gamma", "gamma^2-1", "a_min", "nu_z^2 (a=0.30)",
             "nu_z"], rows, [".0f", ".5f", ".5f", ".4f", ".4f", ".4f"])
    r.line()
    r.line("Same table for a sinusoidal profile, F^2 = a^2/2")
    rows = []
    for t in (2.0, 18.0):
        g = m.gamma(t, m.MHM)
        rows.append([t, g * g - 1.0, math.sqrt(2.0 * (g * g - 1.0)),
                     m.nu_z2(g, 0.30 / math.sqrt(2.0))])
    r.table(["T MeV", "gamma^2-1", "a_min", "nu_z^2 (a=0.30)"], rows,
            [".0f", ".5f", ".4f", ".4f"])
    r.line()
    r.line("Square-wave profile at 18 MeV: straight and 30 deg spiral edges")
    g = m.gamma(18.0, m.MHM)
    rows = []
    for a in (0.15, 0.20, 0.30, 0.40):
        rows.append([a, m.nu_z2(g, a), m.nu_z2(g, a, 30.0)])
    r.table(["a", "nu_z^2 straight", "nu_z^2 spiral 30"], rows,
            [".2f", "+.4f", "+.4f"])
    r.kv("growth per turn with nu_z^2 = -(gamma^2-1)",
         math.exp(2 * math.pi * math.sqrt(g * g - 1.0)), ".2f")
    r.save(SAVE + "we11.txt")


if __name__ == "__main__":
    for f in (we1, we2, we3, we4, we5, we6, we7, we8, we9, we10, we11):
        f()
