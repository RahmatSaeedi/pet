"""Chapter 19: the numbers behind the opening puzzle, the answer figure, the
error ladder of the last main lesson, and the plate against the pool; plus the
plot data that no other program of the chapter writes.

Outputs: expected/l_puzzle.txt, l_errors.txt, l_times.txt, l_scalebars.txt,
l_fv4.txt and the table chapters/19/_19-gen-fv4.qmd; plot data diagrams/data/ch19-mix.csv, ch19-stack.csv, ch19-fv.csv, ch19-scaling.csv.
"""
from __future__ import annotations

import math
import os

import numpy as np

from c19 import R, ROOT, Report, write_csv, model, plate, ch15, k_oxide, oxide_band, water_props, core_energy, fission
from lessons_cd import base
from lessons_f import common


def puzzle():
    """Four layers of the mean plate, ranked by thickness and by temperature drop."""
    p, q3, prod, h, Tb = base()
    kox, _ = k_oxide()
    qs = q3 * p.a
    tox = 20e-6
    rows = [["meat, centre to face", p.a, p.km, qs * p.a / (2 * p.km)],
            ["clad, one sheet", p.c, p.kc, qs * p.c / p.kc],
            ["oxide, 20 um", tox, kox, qs * tox / kox]]
    r = Report()
    r.kv("mean heat flux (plate share)", qs * 1e-4, ".3f", "W/cm2")
    r.table(["layer", "thickness m", "k W/mK", "drop K"], rows, ["", ".3e", ".2f", ".3f"])
    r.kv("water film q''/h", qs / h, ".3f", "K")
    r.kv("sum, clean plate", sum(v[3] for v in rows[:2]) + qs / h, ".3f", "K")
    r.kv("sum with 20 um of oxide", sum(v[3] for v in rows) + qs / h, ".3f", "K")
    r.kv("oxide thickness with the drop of the meat", rows[0][3] * kox / qs * 1e6, ".2f", "um")
    w = water_props(40.0)
    r.kv("still-water thickness with k/h = film", w["k"] / h * 1e6, ".1f", "um")
    r.kv("drop if the 0.38 mm were oxide", qs * p.c / kox, ".1f", "K")
    r.save("companion/ch19/expected/l_puzzle.txt")


def errors():
    """How far each simplification moves the meat-centre temperature at the
    section with the specification hot-spot flux (rise 36.65 K above water)."""
    p, q3, prod, h, Tb = base()
    qs = q3 * prod * p.a
    kox, _ = k_oxide()
    Rtot = 1 / h + p.c / p.kc + p.a / (2 * p.km)
    rise = qs * Rtot
    kt = R("ch19.k_temperature")
    res = model.composite(q3 * prod, p.a, p.c, p.km, p.kc, h, Tb)
    dk = model.kvar_centre(q3 * prod, p.a, p.km, kt["beta_meat_per_K"], kt["T_ref_C"],
                           res["T"]["meat_surface"]) - res["T"]["centre"]
    eps = 0.0318                                            # l_shape: surface/centre - 1
    dm = qs * p.a / (2 * p.km)
    band = oxide_band()["life"]
    comp, ec = fission()[0], core_energy()
    lo, hi = comp["EFR"] / ec, (ec - comp["ENP"] - comp["END"]) / ec
    rows = [["axial conduction (1.15e-4 of the flux)", -1.15e-4 * rise],
            ["source shape in the meat, eps 0.032", dm * (model.nonuniform_drop_ratio(eps) - 1)],
            ["k of the meat with temperature", dk],
            ["10 % of the heat born in the clad", -0.10 * qs * (p.a / (2 * p.km) + p.c / (2 * p.kc))],
            ["plate share, lower bound, for 0.955", rise * (lo / (1 - p.fd) - 1)],
            ["plate share, upper bound, for 0.955", rise * (hi / (1 - p.fd) - 1)],
            ["meat k 10 instead of 50 W/mK", qs * p.a / 2 * (1 / 10.0 - 1 / p.km)],
            ["h 20 % larger", qs / h * (1 / 1.2 - 1)],
            ["h 20 % smaller", qs / h * (1 / 0.8 - 1)],
            ["oxide, end of life, Pawel", qs * band[0] * 1e-6 / kox],
            ["oxide, end of life, Griess", qs * band[1] * 1e-6 / kox]]
    r = Report()
    r.kv("flux of the section", qs * 1e-4, ".2f", "W/cm2")
    r.kv("rise, meat centre above water", rise, ".2f", "K")
    r.table(["what changes", "change K"], rows, ["", "+.3f"])
    r.save("companion/ch19/expected/l_errors.txt")


def times():
    """No heat removal at all, and the time constant of a plate against a pool."""
    p = plate()
    C = p.n_plates * p.w * p.H * (2 * p.a * p.rho_m * p.cp_m + 2 * p.c * p.rho_c * p.cp_c)
    r = Report()
    Cm = p.n_plates * p.w * p.H * 2 * p.a * p.rho_m * p.cp_m
    r.kv("heat capacity of all plates", C * 1e-3, ".2f", "kJ/K")
    r.kv("  meat part", Cm * 1e-3, ".2f", "kJ/K")
    r.kv("plate heating with no cooling", (1 - p.fd) * p.P / C, ".1f", "K/s")
    pool = R("ch22.pool")
    w = water_props(40.0)
    Cp = pool["volume_m3"] * w["rho"] * w["cp"] * 1e3
    r.kv("pool volume (Ch 22, teaching)", pool["volume_m3"], ".0f", "m3")
    r.kv("heat capacity of the pool water", Cp * 1e-6, ".0f", "MJ/K")
    r.kv("pool heating at 10 MW, no outside cooling", p.P / Cp * 3600, ".1f", "K/h")
    tau = Cp / (pool["UA_kW_K"] * 1e3)
    r.kv("pool time constant C/(UA)", tau, ".3e", "s")
    r.kv("  in days", tau / 86400, ".1f", "d")
    r.kv("pool / plate (0.0869 s)", tau / 0.0869, ".1e")
    r.save("companion/ch19/expected/l_times.txt")


def scalebars():
    """The two parts of the highest wall temperature of the mean plate (water
    warming up to that height, film drop there) when power or flow changes."""
    p, c13, Ht, qmean, Rtot = common()
    n = R("ch13.heat_transfer")["flow_exponent"]
    Tin = R("hrr.inlet_temperature")
    fz = model.chopped_cosine_fz(p.H, Ht)
    r = Report()
    rows, out = [], []
    for i, (name, pw, fl) in enumerate((("10 MW, full flow", 1.0, 1.0), ("half the power", 0.5, 1.0),
                                        ("double power", 2.0, 1.0), ("half the flow", 1.0, 0.5),
                                        ("both doubled", 2.0, 2.0))):
        h = c13["h"] * fl ** n
        dT = p.P / c13["Wcp"] * pw / fl
        q0 = qmean * fz * pw
        s = model.s_max(dT, q0, 1 / h, p.H, Ht)
        water = float(model.coolant_T(s, 0.0, dT, p.H, Ht))
        film = q0 / h * math.cos(math.pi * s / Ht)
        rows.append([name, s * 100, water, film, Tin + water + film])
        out.append([i, water, film])
    r.table(["state", "s cm", "water K", "film K", "T_w,max C"], rows,
            ["", "+.2f", ".2f", ".2f", ".2f"])
    r.line("inlet 38 C in every case")
    r.save("companion/ch19/expected/l_scalebars.txt")
    write_csv("diagrams/data/ch19-scaling.csv", ["case", "water", "film"], out)


def gen_fv4():
    """The four-cell march of the finite-volume lesson, as a reader table."""
    pl, q3, prod, h, Tb0 = base()
    n = 2
    dxm, dxc = pl.a / n, pl.c / n
    qs = q3 * pl.a
    xc, T, Tc = model.fv_half_plate(n, n, q3, pl.a, pl.c, pl.km, pl.kc, h, Tb0)
    res = [1 / h, dxc / 2 / pl.kc, dxc / pl.kc, dxc / 2 / pl.kc + dxm / 2 / pl.km, dxm / pl.km]
    flux = [qs, qs, qs, qs, q3 * dxm]
    names = ["آب تا دیواره", "دیواره تا خانه ۴ (غلاف)", "خانه ۴ تا خانه ۳ (غلاف)",
             "خانه ۳ تا خانه ۲ (غلاف به مغز)", "خانه ۲ تا خانه ۱ (مغز)"]
    t, rows = Tb0, []
    for nm, f, rr in zip(names, flux, res):
        t += f * rr
        rows.append((nm, f, rr, f * rr, t))
    assert abs(t - T[0]) < 1e-6, (t, T[0])
    exact = model.composite(q3, pl.a, pl.c, pl.km, pl.kc, h, Tb0)["T"]["centre"]
    r = Report()
    r.table(["step", "q'' W/cm2", "R 1e-6", "dT K", "T C"],
            [[i + 1, f * 1e-4, rr * 1e6, d, tt] for i, (nm, f, rr, d, tt) in enumerate(rows)],
            ["d", ".3f", ".3f", ".4f", ".4f"])
    r.kv("innermost cell by the solver", float(T[0]), ".4f", "C")
    r.kv("exact temperature at that point", exact - q3 * (dxm / 2) ** 2 / (2 * pl.km), ".4f", "C")
    r.kv("source dx^2 / (8 k)", q3 * dxm ** 2 / (8 * pl.km), ".4f", "K")
    r.save("companion/ch19/expected/l_fv4.txt")
    out = ["<!-- GENERATED by companion/ch19/lessons_v5.py; do not edit. -->", "",
           r"| گام | شار گرما ($\mathrm{W/cm^2}$) | مقاومت ($10^{-6}\ \mathrm{m^2\,K/W}$) | "
           r"اختلاف دما ($\mathrm K$) | دمای تازه (${}^\circ\mathrm C$) |",
           "|:--------------------------|:----------:|:------------:|:----------:|:----------:|"]
    for k, (nm, f, rr, d, tt) in enumerate(rows):
        rr = 1 / round(h) if k == 0 else rr     # print 1/h as the text does: 1/17011
        out.append(f"| {nm} | ${f * 1e-4:.2f}$ | ${rr * 1e6:.2f}$ | ${d:.3f}$ | ${tt:.3f}$ |")
    out += ["", ": حساب دستی دمای چهار خانه در صفحه میانگین، از آب به سوی مرکز {#tbl-ch19-fv4}", ""]
    with open(os.path.join(ROOT, "chapters/19/_19-gen-fv4.qmd"), "w", encoding="utf-8",
              newline="\n") as fh:
        fh.write("\n".join(out))


def data():
    """Plot data only."""
    p, c13, Ht, qmean, Rtot = common()
    # conductivity of a mixture against the volume share of the particles
    ph = R("ch19.dispersion_phases")
    km = ph["k_matrix_W_per_mK"]
    rows = []
    for f in np.linspace(0.0, 1.0, 51):
        lo, hi = model.wiener_bounds(km, 20.0, f)
        rows.append([f, hi, lo, model.maxwell(km, 20.0, f)])
    write_csv("diagrams/data/ch19-mix.csv", ["v", "parallel", "series", "maxwell"], rows)
    # two parts of the wall temperature, mean plate: water and film
    dT = p.P / c13["Wcp"]
    Tin = R("hrr.inlet_temperature")
    q0 = qmean * model.chopped_cosine_fz(p.H, Ht)
    s = np.linspace(-p.H / 2, p.H / 2, 121)
    Tb = model.coolant_T(s, Tin, dT, p.H, Ht)
    film = q0 / c13["h"] * np.cos(math.pi * s / Ht)
    write_csv("diagrams/data/ch19-stack.csv", ["s_cm", "water", "film", "wall"],
              [[si * 100, b - Tin, f, b - Tin + f] for si, b, f in zip(s, Tb, film)])
    # error of the finite-volume solution against the number of cells
    pl, q3, prod, h, Tb0 = base()
    exact = model.composite(q3, pl.a, pl.c, pl.km, pl.kc, h, Tb0)["T"]["centre"]
    rows = []
    for n in R("ch19.fv_meshes"):
        xc, T, Tc = model.fv_half_plate(n, n, q3, pl.a, pl.c, pl.km, pl.kc, h, Tb0)
        rows.append([n, abs(T[0] - (exact - q3 * xc[0] ** 2 / (2 * pl.km))) * 1e3])
    write_csv("diagrams/data/ch19-fv.csv", ["cells", "err_mK"], rows)


if __name__ == "__main__":
    puzzle()
    errors()
    times()
    scalebars()
    gen_fv4()
    data()
