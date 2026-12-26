"""Lessons e (beam, heat flux) and g (thick-target yield, saturation, EOB);
writes expected/beam.txt, expected/yield.txt, expected/handover.json."""
from __future__ import annotations

import json
import math
import os

import common  # noqa: F401
from common import data, model as m, Report, ROOT, write_csv
from homayoun.chapters import load

c3 = load(3, "model")
R = c3.Reaction

A_ATOM = {k: v["A"] for k, v in m.MATERIALS.items()}
SPOT_MM = data.reg("cyclotron28.spot_diameter_mm")
I_REF = data.reg("cyclotron28.beam_current_f18_uA")
I_SOL = data.reg("cyclotron28.beam_current_solid_uA")
FOIL_UM = data.reg("cyclotron28.window_foil_um")
E_EXIT_O18 = data.reg("cyclotron28.o18_exit_MeV")

# (key, target element, reaction, product, enrichment key, window, i_uA,
#  irradiation h). Windows, enrichments, durations: Ch 3 values.
TARGETS = {
    "O18": ("O-18(p,n)F-18", "water", R("O-18", "p", ["n"], "F-18"),
            "F-18", 0.98, (18.0, E_EXIT_O18), I_REF,
            data.reg("cyclotron28.f18_run_h")),
    "Ni64": ("Ni-64(p,n)Cu-64", "nickel", R("Ni-64", "p", ["n"], "Cu-64"),
             "Cu-64", 0.95, (12.0, 9.0), I_SOL, 2.0),
    "Zn68": ("Zn-68(p,n)Ga-68", "zinc", R("Zn-68", "p", ["n"], "Ga-68"),
              "Ga-68", 0.98, (14.0, 9.0), I_SOL, 1.0),
    "Y89": ("Y-89(p,n)Zr-89", "yttrium", R("Y-89", "p", ["n"], "Zr-89"),
            "Zr-89", 1.0, (14.0, 9.0), I_SOL,
            data.reg("cyclotron28.zr89_run_h")),
}



def stop(mat: str, source: str = "best"):
    """S(E): 'best' = PSTAR for water, Z-interpolated shell ratio for the
    metals; 'bethe' = bare Bethe; 'copper' = the first draft's copper ratio."""
    if mat == "water":
        return m.s_of("water", "bethe" if source == "bethe" else "pstar")
    if source == "bethe":
        return m.s_of(mat, "bethe")
    return m.s_shell(mat) if source == "copper" else m.s_metal(mat)


def table(name: str, xs: str = "recommended"):
    """sigma table: 'recommended' (IAEA; the chapter's numbers) or 'tendl'
    (TENDL-2019 model table, shown once for comparison)."""
    key, mat, rx, *_ = TARGETS[name]
    th = c3.reaction_threshold(rx)
    if xs == "tendl":
        return m.sigma_table(key, th)
    return m.sigma_recommended(key, th)


# [start: yieldfn]
def y_per_proton(name: str, e_in: float, e_out: float,
                 source: str = "best", xs: str = "recommended") -> float:
    key, mat, rx, prod, theta, *_ = TARGETS[name]
    return m.thick_yield(table(name, xs), e_in, e_out, stop(mat, source),
                         theta, A_ATOM[mat])
# [end: yieldfn]


BANDS = ((18.0, 12.0), (12.0, 8.0), (8.0, 3.0))
RHO_W = 1.0                      # g/cm3, depth in mm of ordinary water


def atoms_per_mm(e: float, xs: str = "recommended") -> float:
    """F-18 atoms made per proton and per mm of water at energy e:
    n sigma, with n = (N_A theta/M) rho.  The stopping power is not in it."""
    n = m.NA * TARGETS["O18"][4] / A_ATOM["water"] * RHO_W      # 1/cm3
    return n * m.interp(e, *table("O18", xs)) * 1e-27 * 0.1     # 1/mm


def depth_profile(step: float = 0.02) -> list:
    """[depth mm, energy, atoms per proton per mm] from 18 to 3 MeV; the
    depth is the sum of dT/S, the same S as the yield integral."""
    sw = m.s_of("water", "pstar")
    n = int(round((18.0 - E_EXIT_O18) / step))
    out, x = [], 0.0
    for k in range(n + 1):
        e = 18.0 - k * step
        if k:
            x += 0.5 * step * (1 / sw(e) + 1 / sw(e + step)) / RHO_W * 10
        out.append([x, e, atoms_per_mm(e)])
    return out


def band_area(prof: list, hi: float, lo: float) -> float:
    """Area under the curve atoms/mm against depth between two energies."""
    p = [q for q in prof if lo - 1e-9 <= q[1] <= hi + 1e-9]
    return sum(0.5 * (a[2] + b[2]) * (b[0] - a[0]) for a, b in zip(p, p[1:]))

def beam() -> None:
    r = Report()
    r.line("Beam current, power and heat flux (teaching values)")
    r.kv("protons/s per microampere", m.particles_per_s(1e-6), ".4e")
    rows = []
    for i in (10.0, 50.0, 100.0):
        rows.append([i, m.particles_per_s(i * 1e-6),
                     m.beam_power(i * 1e-6, 18.0)])
    r.table(["I uA", "protons/s", "P W (18 MeV)"], rows,
            [".0f", ".3e", ".0f"])
    r.line()
    area = math.pi * (SPOT_MM / 20.0) ** 2          # cm2
    p = m.beam_power(I_REF * 1e-6, 18.0)
    r.kv("spot diameter", SPOT_MM, ".0f", "mm")
    r.kv("spot area, uniform", area, ".3f", "cm2")
    r.kv("beam power, 50 uA 18 MeV", p, ".0f", "W")
    r.kv("power flux on the window (uniform)", p / area, ".0f", "W/cm2")
    sig = SPOT_MM / 2 / 2.0                         # mm; FWHM-like choice
    pk = p / (2 * math.pi * (sig / 10.0) ** 2)
    r.kv("Gaussian peak, sigma = d/4", pk, ".0f", "W/cm2")
    r.kv("peak / uniform", pk / (p / area), ".2f")
    r.line()
    sc = m.s_of("copper", "pstar")
    rho, th = common.RHO_CU, FOIL_UM * 1e-4                           # g/cm3, cm
    e_out = m.energy_after(18.0, rho * th, sc)
    de = 18.0 - e_out
    pw = m.beam_power(I_REF * 1e-6, de)
    r.kv("25 um metal foil, energy lost", de, ".3f", "MeV")
    r.kv("power left in the foil, 50 uA", pw, ".1f", "W")
    r.kv("foil heat flux (uniform spot)", pw / area, ".1f", "W/cm2")
    r.kv("foil share of beam power", de / 18.0 * 100, ".2f", "%")
    r.kv("power reaching the target", p - pw, ".0f", "W")
    r.line()
    t_s = rho * th * 1.0
    r.kv("foil volumetric heating (uniform)", pw / (area * th), ".0f",
         "W/cm3")
    r.save("companion/ch28/expected/beam.txt")
    return {"p": p, "flux": p / area, "peak": pk, "foil_w": pw,
            "foil_flux": pw / area, "e_after": e_out, "area": area}


def yields() -> dict:
    r = Report()
    r.line("Thick-target yield, saturation and EOB activity")
    r.line("sigma: IAEA recommended tables (O-18: TECDOC-1211 table; Ni, Zn, Y:")
    r.line("digitized from the published figures). S: PSTAR for water; for Ni,")
    r.line("Zn, Y Bethe times the PSTAR/Bethe ratio interpolated in Z between")
    r.line("neighbours with a PSTAR table (Fe-Cu, Cu-Ge, Ge-Mo)")
    r.line()
    out = {}
    rows = []
    for name, (key, mat, rx, prod, theta, win, i_ua, t_h) in TARGETS.items():
        yb = y_per_proton(name, *win, "bethe")
        y = y_per_proton(name, *win)
        th = data.half_life(prod, "s")
        sat = m.sat_activity(y, i_ua * 1e-6) / 1e9
        eob = m.eob_activity(y, i_ua * 1e-6, t_h * 3600.0, th) / 1e9
        sat_ua = m.sat_activity(y, 1e-6) / 1e9
        rows.append([name, f"{win[0]:.0f}->{win[1]:.0f}", y, 1 / y, sat_ua,
                     (yb / y - 1) * 100])
        out[name] = {"y": y, "yb": yb, "sat_ua": sat_ua, "sat": sat,
                     "eob": eob, "i": i_ua, "t_h": t_h, "th_s": th,
                     "win": win, "prod": prod, "theta": theta,
                     "sat_frac": 1 - 2 ** (-t_h * 3600.0 / th)}
    r.table(["target", "window", "Y/proton", "protons/atom", "GBq/uA sat",
             "bare Bethe %"], rows, [".4s", "s", ".4e", ".0f", ".3f", "+.1f"])
    r.line("(bare Bethe %: yield with S = Bethe without the shell ratio,")
    r.line(" relative to the yield above, on the base of the yield above)")
    r.line()
    rows = []
    for name, d in out.items():
        rows.append([name, d["i"], d["t_h"], d["sat_frac"], d["sat"],
                     d["eob"]])
    r.table(["target", "I uA", "t h", "1-2^-t/T", "A_sat GBq", "A_EOB GBq"],
            rows, [".4s", ".0f", ".1f", ".4f", ".1f", ".1f"])
    r.line()
    o = out["O18"]
    # what the change of data moved: model table, first-draft copper ratio
    r.line("What the choice of data changes (base: the yield of the table above)")
    rows = []
    for name, (key, mat, rx, prod, theta, win, i_ua, t_h) in TARGETS.items():
        yt = y_per_proton(name, *win, xs="tendl")
        row = [name, yt, (yt / out[name]["y"] - 1) * 100]
        if mat != "water":
            yc = y_per_proton(name, *win, "copper")
            row.append((yc / out[name]["y"] - 1) * 100)
        else:
            row.append(0.0)
        rows.append(row)
    r.table(["target", "Y TENDL", "TENDL %", "Cu-ratio S %"], rows,
            [".4s", ".4e", "+.1f", "+.2f"])
    r.line()
    # TECDOC-1211 Table 5.2.5b: the agency's yields from the SAME sigma table
    # for a target of PURE oxygen-18; here: oxygen PSTAR, oxygen atoms
    pub = data.nuclear()["yield_tables_published"]["O-18(p,n)F-18"]
    sp = data.nuclear()["stopping_power28"]
    eo = [float(x) for x in sp["E_MeV"]]
    so = [float(x) for x in sp["O"]["S_total"]]
    s_ox = (lambda t: m.interp(t, eo, so))
    a_o = data.nuclear()["atomic_weight"]["O"]["value"]
    tab_o = table("O18")
    th_o18 = c3.reaction_threshold(TARGETS["O18"][2])
    r.line("Check against IAEA-TECDOC-1211 Table 5.2.5b (saturation, 1 uA)")
    r.line("pure O-18 target: oxygen PSTAR S, one O-18 atom per oxygen atom;")
    r.line("integral from the threshold up. What differs: the agency's own")
    r.line("stopping power and integration; same sigma table")
    rows = []
    for e0, a2 in zip(pub["E_MeV"], pub["A2_GBq_sat_1uA"]):
        yo = m.thick_yield(tab_o, float(e0), th_o18 + 1e-6, s_ox, 1.0, a_o)
        yw = m.thick_yield(tab_o, float(e0), th_o18 + 1e-6,
                           m.s_of("water", "pstar"), 1.0, A_ATOM["water"])
        so_ = m.sat_activity(yo, 1e-6) / 1e9
        sw_ = m.sat_activity(yw, 1e-6) / 1e9
        rows.append([float(e0), float(a2), so_, (so_ / float(a2) - 1) * 100,
                     sw_, so_ / sw_])
    r.table(["E MeV", "TECDOC GBq", "pure O-18", "diff %", "water th=1",
             "O/water"], rows, [".1f", ".2f", ".3f", "+.2f", ".3f", ".3f"])
    sw10 = m.interp(10.0, *m.pstar("water")[:2])
    r.kv("S per molecule water / S per atom O, 10 MeV",
         sw10 * A_ATOM["water"] / (s_ox(10.0) * a_o), ".3f")
    r.kv("electrons per molecule / per atom", 10 / 8, ".3f")
    r.line()
    # saturation yield vs window start for O-18
    rows = []
    for e_in in (12.0, 14.0, 16.0, 17.6, 18.0):
        yy = y_per_proton("O18", e_in, 3.0)
        rows.append([e_in, yy, m.sat_activity(yy, 1e-6) / 1e9,
                     m.eob_activity(yy, 50e-6, 3600.0, o["th_s"]) / 1e9])
    r.table(["E_in MeV", "Y/proton", "GBq/uA sat", "EOB 50uA 1h GBq"], rows,
            [".1f", ".4e", ".3f", ".1f"])
    y176 = y_per_proton("O18", 17.604, 3.0)
    r.kv("after the 25 um foil: Y/proton", y176, ".4e")
    r.kv("A_EOB per target, 50 uA, 1 h", m.eob_activity(
        y176, 50e-6, 3600.0, o["th_s"]) / 1e9, ".1f", "GBq")
    r.kv("two targets", 2 * m.eob_activity(
        y176, 50e-6, 3600.0, o["th_s"]) / 1e9, ".1f", "GBq")
    r.kv("register cap (IAEA RRS 3, 2 x 166.5)", data.reg(
        "cyclotron.f18_max_eob_GBq"), ".1f", "GBq")
    r.kv("computed / register", 2 * m.eob_activity(
        y176, 50e-6, 3600.0, o["th_s"]) / 1e9 / data.reg(
        "cyclotron.f18_max_eob_GBq"), ".3f")
    # share of the yield made in each part of the path (lesson g-yield)
    r.line()
    for lo, hi in ((3.0, 8.0), (8.0, 12.0), (12.0, 18.0)):
        r.kv(f"share made between {hi:g} and {lo:g} MeV",
             y_per_proton("O18", hi, lo) / o["y"], ".3f")
    sw_ = m.s_of("water", "pstar")
    for lo, hi in ((3.0, 8.0), (8.0, 12.0), (12.0, 18.0)):
        r.kv(f"depth of that part, {hi:g} to {lo:g} MeV",
             10 * (m.csda_range(hi, sw_) - m.csda_range(lo, sw_)), ".3f", "mm")
    # the same shares as AREAS of the plotted curve: atoms per proton per mm
    # against depth (figure ch28-integrand)
    prof = depth_profile()
    r.line()
    r.line("Atoms per proton per mm against depth (the curve of the figure)")
    rows = []
    for hi, lo in BANDS:
        a = band_area(prof, hi, lo)
        d = [q[0] for q in prof if lo - 1e-9 <= q[1] <= hi + 1e-9]
        rows.append([f"{hi:.0f}->{lo:.0f}", d[0], d[-1], a, a / o["y"]])
    r.table(["band MeV", "from mm", "to mm", "area = atoms/proton", "share"],
            rows, [".9s", ".3f", ".3f", ".4e", ".3f"])
    r.kv("sum of the areas", sum(q[3] for q in rows), ".4e")
    pk = max(prof, key=lambda q: q[2])
    r.kv("largest value, per proton per mm", pk[2], ".3e")
    r.kv("  at energy", pk[1], ".2f", "MeV")
    r.kv("  at depth", pk[0], ".2f", "mm")
    r.kv("value at 18 MeV", prof[0][2], ".3e")
    r.kv("sigma(8)/sigma(18)", m.interp(8.0, *table("O18"))
         / m.interp(18.0, *table("O18")), ".2f")
    write_csv("diagrams/data/ch28-permm.csv",
              ["x_mm", "E", "per_mm_1e4", "tendl_1e4"],
              [[q[0], q[1], q[2] * 1e4, atoms_per_mm(q[1], "tendl") * 1e4]
               for q in prof[::5]])
    # slab stepping check: reactions per proton through water slices
    sw = m.s_of("water", "pstar")
    tab = table("O18")
    e, x, tot, dx = 18.0, 0.0, 0.0, 0.0005
    na_h2o = m.NA * 0.98 / A_ATOM["water"]
    while e > 3.0:
        tot += na_h2o * m.interp(e, *tab) * 1e-27 * dx
        e = m.energy_after(e, dx, sw)
        x += dx
    r.line()
    r.kv("slab stepping, 0.5 mg/cm2 slabs", tot, ".4e")
    r.kv("depth from 18 to 3 MeV", x, ".4f", "g/cm2")
    r.kv("depth from PSTAR ranges", 0.3524 - 0.01499, ".4f", "g/cm2")
    more(r, o)
    r.save("companion/ch28/expected/yield.txt")
    return out


def more(r, o: dict) -> None:
    """Numbers of the lessons g-yield, g-sat and g-limits that are not in
    the tables above."""
    sw = m.s_of("water", "pstar")
    tab = table("O18")
    na = m.NA * TARGETS["O18"][4] / A_ATOM["water"]
    e_w, _, r_w = m.pstar("water")
    r18 = r_w[e_w.index(18.0)]
    r.line()
    r.line("O-18 nuclei beside the path, and the mean cross section")
    depth = r18 - r_w[e_w.index(3.0)]
    r.kv("O-18 nuclei per cm2, 18 MeV to rest", na * r18, ".3e", "1/cm2")
    r.kv("O-18 nuclei per cm2, 18 to 3 MeV", na * depth, ".3e", "1/cm2")
    r.kv("mean sigma on the way, Y / (that number)",
         o["y"] / (na * depth) * 1e27, ".0f", "mb")
    r.line()
    r.line("Water against pure O-18, per gram and per O-18 nucleus")
    sp = data.nuclear()["stopping_power28"]
    eo = [float(x) for x in sp["E_MeV"]]
    so = [float(x) for x in sp["O"]["S_total"]]
    a_o = data.nuclear()["atomic_weight"]["O"]["value"]
    m18 = 18.0 + data.mass_excess("O-18") / 931.49410     # g/mol
    mw18 = 2 * data.nuclear()["atomic_weight"]["H"]["value"] + m18
    nuc = mw18 / m18
    rows = []
    for t in (6.0, 10.0, 18.0):
        s_w = m.interp(t, e_w, m.pstar("water")[1]) * A_ATOM["water"] / mw18
        s_o = m.interp(t, eo, so) * a_o / m18
        rows.append([t, s_w, s_o, s_w / s_o, s_w / s_o * nuc])
    r.kv("O-18 nuclei per gram, pure O-18 / O-18 water", nuc, ".3f")
    r.table(["T MeV", "S H2(18)O", "S 18O", "per gram", "per O-18 nucleus"],
            rows, [".0f", ".2f", ".2f", ".3f", ".3f"])
    r.line()
    r.line("Per microampere at saturation: this chapter, the guide, measured")
    sat = o["sat_ua"]
    r.kv("water, theta = 0.98, no foil", sat, ".2f", "GBq/uA")
    r.kv("water, theta = 1, no foil", sat / 0.98, ".2f", "GBq/uA")
    e_f = m.energy_after(18.0, common.RHO_CU * FOIL_UM * 1e-4,
                         m.s_of("copper", "pstar"))
    sat_f = m.sat_activity(y_per_proton("O18", e_f, 3.0), 1e-6) / 1e9
    r.kv("water, theta = 0.92, no foil", sat * 0.92 / 0.98, ".2f", "GBq/uA")
    r.kv("water, theta = 0.92, after the foil", sat_f * 0.92 / 0.98, ".2f",
         "GBq/uA")
    guide = data.reg("cyclotron.f18_max_eob_GBq") / 2
    r.kv("guide figure, GBq per target-hour at 50 uA", guide, ".1f", "GBq")
    r.kv("  as saturation per uA", guide / (50 * o["sat_frac"]), ".2f",
         "GBq/uA")
    r.line()
    r.line("Is the target used up? 1 h at 50 uA, 10 mm spot, theta = 0.98")
    lam = math.log(2) / o["th_s"]
    made = o["y"] * m.particles_per_s(50e-6) * 3600.0
    area = math.pi * (SPOT_MM / 20.0) ** 2
    col = area * r18 * na
    r.kv("F-18 atoms made (decay not counted)", made, ".2e")
    r.kv("O-18 nuclei in the column under the spot, to 3.52 mm", col, ".2e")
    r.kv("ratio", made / col, ".1e")
    r.kv("lambda t of 1 h", lam * 3600, ".3f")
    r.line()
    r.line("Protons lost to nuclear reactions in the water (TENDL-2019")
    r.line("nonelastic cross section of p + O-18, model data; the two")
    r.line("hydrogen nuclei add no reaction below the pion threshold)")
    ne = data.nuclear()["nonelastic_cross_sections28"]["O-18(p,nonelastic)"]
    xs = [[float(x) for x in ne["E_MeV"]], [float(x) for x in ne["xs_mb"]]]
    lost = m.thick_yield(xs, 18.0, 1.0, sw, 1.0, A_ATOM["water"])
    r.kv("share lost from 18 MeV to rest (1 MeV)", lost * 100, ".2f", "%")
    n_e = 1500
    h = (18.0 - 3.0) / n_e
    acc, wy, wl = 0.0, 0.0, 0.0
    n1 = m.NA / A_ATOM["water"] * 1e-27
    for k in range(n_e):
        em = 18.0 - (k + 0.5) * h
        d = h / sw(em) * n1
        acc += m.interp(em, *xs) * d
        w = m.interp(em, *tab) * d
        wy += w
        wl += w * acc
    r.kv("mean loss weighted with where F-18 is made", wl / wy * 100, ".2f",
         "%")
    r.line()
    r.line("Sensitivity d ln Y / d ln T_in: exit energy fixed, against")
    r.line("thickness fixed (formula, and a real step of +0.1 MeV)")
    rows = []
    for n in ("O18", "Ni64", "Zn68", "Y89"):
        key, mat, rx, prod, theta, win, *_ = TARGETS[n]
        s, tb = stop(mat), table(n)
        a = m.sens_exit_fixed(tb, *win, s)
        if n == "O18":
            y1 = m.yield_integral(tb, *win, s)
            y2 = m.yield_integral(tb, win[0] + 0.1, win[1], s)
            rows.append([n, a, a, (y2 / y1 - 1) * 100])
            continue
        b = m.sens_thickness_fixed(tb, *win, s)
        thick = m.yield_integral(([0.0, 100.0], [1.0, 1.0]), *win, s)
        e2 = m.exit_energy(win[0] + 0.1, thick, s)
        y1 = m.yield_integral(tb, *win, s)
        y2 = m.yield_integral(tb, win[0] + 0.1, e2, s)
        rows.append([n, a, b, (y2 / y1 - 1) * 100])
    r.table(["target", "exit fixed", "thickness fixed", "+0.1 MeV: dY/Y %"],
            rows, [".4s", "+.2f", "+.2f", "+.2f"])
    r.line("(water: the proton stops in it, so the two are one number)")
    r.kv("water: T_in (sigma/S)_in", 18.0 * m.interp(18.0, *tab) / sw(18.0),
         ".2f")
    r.kv("water: integral of sigma/S", m.yield_integral(tab, 18.0, 3.0, sw),
         ".2f")
    r.line()
    r.line("Linear against logarithmic interpolation of S between table rows")
    le = [math.log(x) for x in e_w]
    ls = [math.log(x) for x in m.pstar("water")[1]]

    def s_log(t: float) -> float:
        return math.exp(m.interp(math.log(t), le, ls))

    yl = m.thick_yield(tab, 18.0, 3.0001, s_log, 0.98, A_ATOM["water"])
    r.kv("Y with log-log S / Y with linear S - 1", (yl / o["y"] - 1) * 100,
         "+.2f", "%")


# Stable hand-over key names are literals: never built from computed or
# teaching values (a changed foil, current or duration changes the VALUE,
# not the name).  Window energies are published as values as well.
KEY_PREFIX = {"O18": "yield.O18.F-18.18to3MeV",
              "Ni64": "yield.Ni64.Cu-64.12to9MeV",
              "Zn68": "yield.Zn68.Ga-68.14to9MeV",
              "Y89": "yield.Y89.Zr-89.14to9MeV"}
STOP_NOTE = {"O18": "sigma IAEA recommended table (IAEA-TECDOC-1211, 2001, Table 5.2.5a, tag a), PSTAR water S",
             "Ni64": "sigma IAEA recommended curve, READ FROM A FIGURE (Hermanne et al. 2021 Fig. 7(b), U-274; the numeric table was not opened), S = Bethe x PSTAR/Bethe ratio interpolated in Z between Fe and Cu",
             "Zn68": "sigma IAEA recommended curve, READ FROM A FIGURE (Tarkanyi et al. 2019 Fig. 62, U-274; the numeric table was not opened), S = Bethe x PSTAR/Bethe ratio interpolated in Z between Cu and Ge",
             "Y89": "sigma IAEA recommended curve, READ FROM A FIGURE (Tarkanyi et al. 2019 Fig. 111, U-274; the numeric table was not opened), S = Bethe x PSTAR/Bethe ratio interpolated in Z between Ge and Mo"}
XS_SRC = {"O18": "sigma IAEA-TECDOC-1211 Table 5.2.5a (recommended)",
          "Ni64": "sigma IAEA recommended, digitized from Hermanne et al. 2021 (U-274)",
          "Zn68": "sigma IAEA recommended, digitized from Tarkanyi et al. 2019 (U-274)",
          "Y89": "sigma IAEA recommended, digitized from Tarkanyi et al. 2019 (U-274)"}
S_SRC = {"O18": "S PSTAR water", "Ni64": "S Bethe x PSTAR ratio of Fe and Cu",
         "Zn68": "S Bethe x PSTAR ratio of Cu and Ge", "Y89": "S Bethe x PSTAR ratio of Ge and Mo"}

# Provenance convention of this hand-over (D-929, D-933, D-936).  Tags are the four
# book states: a evaluated data, b benchmark / published reference, c illustrative
# teaching assumption, m computed by this book.  Every tag below is AUTHORED for the
# value it sits on; none is derived from a source string or from the old tag.
# No value here is read straight from a library or a publication, so no key is (a) or (b):
# the IAEA recommended sigma (tag a) and PSTAR S are INPUTS to a book-computed integral (m),
# and the register run value 333 GBq (IAEA RRS 3, tag b) is only the denominator of one ratio.
# Since 2026-12-11 the yields use the recommended tables; TENDL-2019 appears only in the
# lesson's comparison (yield.txt), never in a published value.
# RETRIEVED convention (one for the whole chapter): the date on which this provenance
# was authored and the numbers last recomputed; computed values have no retrieval date.
RETRIEVED = "2026-12-23"
# Ledger ids of the four teaching inputs of each target, one set per key: the
# notes below are written from these, never typed (review of 2026-12-23).
LEDGER = {
    "O18": {"energy_in": "A-001", "energy_out": "A-549", "enrichment": "A-043",
            "current": "A-544", "run": "A-550"},
    "Ni64": {"energy_in": "A-041", "energy_out": "A-041", "enrichment": "A-040",
             "current": "A-544", "run": "A-042"},
    "Zn68": {"energy_in": "A-045", "energy_out": "A-045", "enrichment": "A-044",
             "current": "A-544", "run": "A-045"},
    "Y89": {"energy_in": "A-046", "energy_out": "A-046",
            "enrichment": "natural yttrium is Y-89 only",
            "current": "A-544", "run": "A-550"},
}
PROG = "Chapter 28 program companion/ch28/p_yield.py"


def handover(b: dict, y: dict) -> None:
    d = {}

    def put(k, v, unit, note, tag, source):
        assert tag in ("a", "b", "c", "m"), k
        assert note.strip() and source.strip() and RETRIEVED, k
        d[k] = {"value": float(v), "unit": unit, "note": note, "tag": tag,
                "source": source, "retrieved": RETRIEVED}

    def reg(ledger: str, what: str) -> str:
        return f"Homayoun register, {what} (ledger {ledger}), teaching value"

    # ---- beam and window: inputs first (tag c), then what the book computes from them
    i_ref = I_REF
    e0 = 18.0                        # extracted energy, A-001 (tag c)
    b0 = data.reg("cyclotron28.b0_centre_T")
    put("beam.energy_extracted", 18.0, "MeV",
        "illustrative: generic negative-ion medical cyclotron, brief range about 16 to 18 MeV (A-001); "
        "a teaching choice, not a machine specification", "c",
        reg("A-001", "cyclotron.energy"))
    put("beam.simultaneous_beams", 2, "",
        "illustrative: two simultaneous extracted beams (A-001)", "c",
        reg("A-001", "cyclotron.beams"))
    put("beam.central_field", data.reg("cyclotron28.b0_centre_T"), "T",
        "illustrative: generic teaching field (A-540), not a machine parameter", "c",
        reg("A-540", "cyclotron28.b0_centre_T"))
    put("beam.rf_frequency_h4", 4 * m.f_cyclotron(b0, 0, m.MHM) / 1e6, "MHz",
        "computed (tag m): H-minus, harmonic 4, f = 4 q B0 / (2 pi m); rests on two (c) inputs, "
        f"B0 = {b0:g} T (A-540) and harmonic 4 (A-541), so it is a teaching frequency, not a machine value", "m",
        PROG + "; inputs A-540, A-541 (tag c), H-minus mass from Chapter 28 model")
    put("beam.extraction_radius_18MeV", m.radius_at_t(e0, b0, m.MHM), "m",
        f"computed (tag m): isochronous H-minus, beta = r / R0 at T = {e0:g} MeV; rests on B0 = {b0:g} T (A-540, tag c) "
        f"and on the extraction energy {e0:g} MeV (A-001, tag c)", "m",
        PROG + "; inputs A-540, A-001 (tag c)")
    put("beam.protons_per_s_per_uA", m.particles_per_s(1e-6), "1/s",
        "computed (tag m): N = I / e for I = 1 microampere, e the exact SI elementary charge; "
        "no teaching input", "m", PROG + "; e exact (SI 2019)")
    put("beam.power_18MeV_50uA", b["p"], "W",
        f"computed (tag m): P = I T / e, per beam, I = {i_ref:g} uA (A-544, tag c), T = {e0:g} MeV (A-001, tag c)", "m",
        PROG + "; inputs A-544, A-001 (tag c)")
    put("beam.power_total_two_beams", 2 * b["p"], "W",
        f"computed (tag m): two simultaneous beams, 2 x per-beam power, each {i_ref:g} uA at {e0:g} MeV "
        "(A-001, A-544, tag c)", "m", PROG + "; inputs A-001, A-544 (tag c)")
    put("window.spot_diameter", SPOT_MM, "mm",
        "illustrative: beam spot on the window (A-543)", "c",
        reg("A-543", "cyclotron28.spot_diameter_mm"))
    put("window.beam_power_flux_uniform", b["flux"], "W/cm2",
        f"computed (tag m): {i_ref:g} uA, {e0:g} MeV, uniform {SPOT_MM:g} mm spot; rests on current "
        "(A-544), energy (A-001) and spot (A-543), all tag c", "m",
        PROG + "; inputs A-544, A-001, A-543 (tag c)")
    put("window.beam_power_flux_gauss_peak", b["peak"], "W/cm2",
        f"computed (tag m): Gaussian sigma = d/4 with d = {SPOT_MM:g} mm, peak = 2 x uniform; "
        "inputs as the uniform flux (tag c)", "m",
        PROG + "; inputs A-544, A-001, A-543 (tag c)")
    put("window.foil_25um.energy_after", b["e_after"], "MeV",
        f"computed (tag m): {FOIL_UM:g} um copper foil taken from PSTAR copper stopping power as a stand-in, "
        f"rho from materials28, beam {e0:g} MeV; rests on the foil choice (A-545, tag c)", "m",
        PROG + "; PSTAR copper S (NIST), foil A-545 (tag c)")
    put("window.foil_25um.heat_flux_uniform", b["foil_flux"], "W/cm2",
        f"computed (tag m): power left in the {FOIL_UM:g} um foil at {i_ref:g} uA over the uniform "
        f"{SPOT_MM:g} mm spot; inputs A-545, A-544, A-543 (tag c)", "m",
        PROG + "; inputs A-545, A-544, A-543 (tag c)")
    put("window.foil_25um.heat_flux_gauss_peak", 2 * b["foil_flux"], "W/cm2",
        f"computed (tag m): Gaussian peak = 2 x uniform, d = {SPOT_MM:g} mm; inputs as the uniform "
        "foil heat flux (tag c)", "m", PROG + "; inputs A-545, A-544, A-543 (tag c)")
    # ---- yields: window, enrichment, current and duration are (c) inputs, generated into the notes
    for n, v in y.items():
        pre = KEY_PREFIX[n]
        e_in, e_out = v["win"]
        led = LEDGER[n]
        # no window foil: the beam enters the target with the stated energy
        w = f"{e_in:g} to {e_out:g} MeV (beam energy window, no window foil)"
        th_n = TARGETS[n][4]
        put(pre + ".energy_in", e_in, "MeV",
            f"illustrative: energy at which the beam enters the target, start of {w}; ledger {led['energy_in']}", "c",
            reg(led["energy_in"], "energy at target entry"))
        put(pre + ".energy_out", e_out, "MeV",
            f"illustrative: lower end of {w}; ledger {led['energy_out']}", "c",
            reg(led["energy_out"], "lower end of the beam energy window"))
        put(pre + ".enrichment", th_n, "",
            f"illustrative: isotopic fraction theta = {th_n:g} of the target material; ledger {led['enrichment']}", "c",
            reg(led["enrichment"], "isotopic fraction of the target"))
        basis = (f"per incident proton, window {w}, enriched target material at .enrichment = {th_n:g} "
                 "(theta already INCLUDED; do not divide by theta again); ")
        put(pre + ".per_proton", v["y"], "1/proton",
            "computed (tag m): " + basis + STOP_NOTE[n] +
            "; the window and enrichment are tag c, so this is a teaching yield", "m",
            PROG + "; " + XS_SRC[n] + "; " + S_SRC[n])
        put(pre + ".saturation_per_uA", v["sat_ua"], "GBq/uA",
            f"computed (tag m): Y I / e per microampere, window {w}, theta {th_n:g} included; " + STOP_NOTE[n] +
            "; window tag c", "m",
            PROG + "; " + XS_SRC[n] + "; " + S_SRC[n])
        put(pre + ".beam_current", v["i"], "uA",
            f"illustrative: beam current on this target; ledger {led['current']}", "c",
            reg(led["current"], "beam current on the target"))
        put(pre + ".run_hours", v["t_h"], "h",
            f"illustrative: irradiation duration of this run; ledger {led['run']}", "c",
            reg(led["run"], "irradiation duration"))
        put(pre + ".saturation_at_beam_current", v["sat"], "GBq",
            f"computed (tag m): A_sat at .beam_current = {v['i']:g} uA, window {w}, theta {th_n:g} included; "
            "current and window tag c", "m",
            PROG + "; " + XS_SRC[n] + "; " + S_SRC[n])
        put(pre + ".EOB_at_run", v["eob"], "GBq",
            f"computed (tag m): A_sat (1 - 2^(-t/T)) with t = .run_hours = {v['t_h']:g} h, T = half-life of "
            f"{v['prod']}, at .beam_current = {v['i']:g} uA, window {w}, theta {th_n:g} included; "
            "current, duration and window tag c", "m",
            PROG + "; " + XS_SRC[n] + "; " + S_SRC[n] + "; half-life from the data layer")
    # ---- after the foil: energy window starts at the foil exit energy
    e_f = b["e_after"]
    o = y["O18"]
    e_end = o["win"][1]
    wf = f"{e_f:.2f} to {e_end:g} MeV"         # behind the window foil
    th_o = TARGETS["O18"][4]
    yf = y_per_proton("O18", e_f, e_end)
    th = o["th_s"]
    pre = "yield.O18.F-18.after_foil"
    put(pre + ".energy_in", e_f, "MeV",
        f"computed (tag m): beam energy after the {FOIL_UM:g} um foil, {e0:g} MeV in (A-545, A-001, tag c)", "m",
        PROG + "; PSTAR copper S (NIST), foil A-545 (tag c)")
    src_f = PROG + "; " + XS_SRC["O18"] + "; S PSTAR water; foil A-545 and current A-544 (tag c)"
    put(pre + ".per_proton", yf, "1/proton",
        f"computed (tag m): per incident proton, window {wf} after the {FOIL_UM:g} um foil, enriched water "
        f"theta {th_o:g} INCLUDED; " + STOP_NOTE["O18"] +
        "; window and foil tag c, so a teaching yield", "m", src_f)
    put(pre + ".saturation_per_uA", m.sat_activity(yf, 1e-6) / 1e9, "GBq/uA",
        f"computed (tag m): Y I / e per microampere, window {wf}, theta {th_o:g} included; window and foil tag c",
        "m", src_f)
    ea = m.eob_activity(yf, I_REF * 1e-6, 3600.0, th) / 1e9
    reg_val = data.reg("cyclotron.f18_max_eob_GBq")
    two = 2 * ea
    r = two / reg_val
    put(pre + ".EOB_1h_50uA_per_target", ea, "GBq",
        f"computed (tag m): 1 h at {I_REF:g} uA (A-544), one target, window {wf}, theta {th_o:g} included; "
        "current, duration and window tag c", "m", src_f)
    put(pre + ".EOB_1h_50uA_two_targets", two, "GBq",
        f"computed (tag m): two targets, 1 h at {I_REF:g} uA each, window {wf} with the IAEA recommended sigma "
        f"and the {FOIL_UM:g} um foil, so it is NOT the register run value {reg_val:g} GBq (tag b, IAEA RRS No. 3 "
        f"section 5.2.1, about 167 GBq per target-hour at 50 uA over 14 to 19 MeV, a planning figure whose "
        f"derivation is not given there); the register value is {100 * (reg_val / two - 1):.1f} % above this "
        f"one (Chapter 28 base) and this one is {100 * (1 - two / reg_val):.1f} % below it (register base); "
        "the register value is a reference, not a limit", "m",
        src_f + "; compared with register cyclotron.f18_max_eob_GBq (IAEA RRS No. 3, tag b)")
    put(pre + ".ratio_to_register_value", r, "",
        f"computed (tag m): ratio of the two-target value above ({wf}, IAEA recommended sigma, foil) to the register value "
        f"{reg_val:g} GBq (tag b); base = register value, so the ratio {r:.3f} means {100 * (1 - r):.1f} % "
        f"below the register value, equivalently {100 * (1 / r - 1):.1f} % on the Chapter 28 base; "
        "a ratio of a teaching-input result to a reference is not itself a benchmark", "m",
        src_f + "; denominator register cyclotron.f18_max_eob_GBq (IAEA RRS No. 3, tag b)")
    path = os.path.join(ROOT, "companion", "ch28", "expected",
                        "handover.json")
    with open(path, "w", encoding="utf-8", newline="\n") as fh:
        json.dump(d, fh, indent=1, ensure_ascii=False)
        fh.write("\n")


if __name__ == "__main__":
    b = beam()
    y = yields()
    handover(b, y)
