"""Lessons 16-b-chain, 16-c-endf, 16-d-reconstruct (+ WE 16-7), 16-d-doppler,
16-d-urr, 16-d-groups: the nuclear-data programs of Chapter 16.

Outputs (companion/ch16/expected/): l_chain, l_endf, l_reconstruct,
l_doppler, l_urr, l_groups; plot data diagrams/data/ch16-reconstruct.csv,
ch16-doppler.csv.
"""
from __future__ import annotations

import math

import numpy as np

from common import kb, load, model, nd16, reg, u238_awr, u238_radius_fm, u238_rows
from homayoun.report import Report, write_csv

m6 = load(6, "model")
m8 = load(8, "model")


def res667():
    """The 6.674 eV s-wave level of U-238 (ENDF/B-VIII.0 MF2, Ch 6 overlay)."""
    for r in u238_rows():
        if 6.0 < r[0] < 7.0:
            return r
    raise KeyError


def cap0(e):
    """0 K single-level capture of all stored U-238 levels (SLBW sum)."""
    return m6.slbw_capture(np.atleast_1d(e), u238_rows(), u238_awr(), 0.0)


# ----------------------------------------------------------------- l_chain
def chain():
    """Unknowns of a brute-force fine calculation of the HRR core (A-311)."""
    v = reg("ch16.brute_mesh")
    nx_plate, ny, nz, n_e, n_om = v
    n_el = reg("hrr.n_standard") + reg("hrr.n_control")
    plates = reg("hrr.plates_standard")
    cells = n_el * plates * nx_plate * ny * nz
    unknowns = cells * n_e * n_om
    nodal = n_el * 2 * reg("ch16.nodal_axial")
    return {"cells": cells, "unknowns": unknowns, "bytes": 8.0 * unknowns,
            "nodal": nodal, "inputs": v, "n_el": n_el, "plates": plates}


def out_chain():
    c = chain()
    r = Report()
    nx_plate, ny, nz, n_e, n_om = c["inputs"]
    r.line("Brute-force fine calculation of the HRR core: counting unknowns")
    r.kv("elements (standard + control)", c["n_el"], "d")
    r.kv("plates per standard element", c["plates"], "d")
    r.kv("x cells per plate", nx_plate, "d")
    r.kv("y cells, z cells", f"{ny:d}, {nz:d}")
    r.kv("space cells", c["cells"], ".3e")
    r.kv("energy points", n_e, ".1e")
    r.kv("directions", n_om, "d")
    r.kv("unknowns", c["unknowns"], ".3e")
    r.kv("memory at 8 bytes each", c["bytes"] / 1e12, ".0f", "TB")
    r.kv("two-group nodal unknowns", c["nodal"], "d")
    r.kv("ratio brute force / nodal", c["unknowns"] / c["nodal"], ".2e")
    r.save("companion/ch16/expected/l_chain.txt")


# ------------------------------------------------------------------ l_endf
def endf():
    rec = nd16()["h1_capture_record"]
    lines = rec["lines"]
    e = rec["E_eV"]
    s = rec["sigma_b"]
    # parse the 4th line as the program would
    fields = [model.endf_float(lines[3][11 * k:11 * k + 11]) for k in range(6)]
    i1, i2 = e.index(2.53e-2), e.index(1.0e-1)
    out = {}
    for law in (2, 5):
        out[law] = model.interp_law(e[i1], e[i2], s[i1], s[i2], 0.05, law)
    slope = model.loglog_slope(e[i1], e[i2], s[i1], s[i2])
    one_v = s[i1] * math.sqrt(0.0253 / 0.05)
    return {"rec": rec, "fields": fields, "lin": out[2], "log": out[5],
            "slope": slope, "one_v": one_v, "s0253": s[i1]}


def out_endf():
    d = endf()
    rec = d["rec"]
    r = Report()
    r.line("ENDF/B-VIII.0 H-1, MF3/MT102 (capture): the first record lines")
    for ln in rec["lines"][:6]:
        r.line(ln[:66] + " |" + ln[66:].strip())
    r.save("companion/ch16/expected/l_endf_record.txt")
    r = Report()
    r.line("Line 4 read as six ENDF numbers:")
    r.line("  " + "  ".join(f"{v:.6g}" for v in d["fields"]))
    r.kv("interpolation regions NBT", str(rec["nbt"]))
    r.kv("interpolation laws INT", str(rec["int"]))
    r.kv("points in the section", rec["n_points"], "d")
    r.kv("sigma at 0.0253 eV", d["s0253"], ".7f", "b")
    r.kv("sigma(0.05 eV), law 2 lin-lin", d["lin"], ".5f", "b")
    r.kv("sigma(0.05 eV), law 5 log-log", d["log"], ".5f", "b")
    r.kv("1/v value at 0.05 eV", d["one_v"], ".5f", "b")
    r.kv("log-log slope 0.0253-0.1 eV", d["slope"], ".5f")
    r.kv("H-1 elastic at 0.0253 eV", rec["elastic_0253_b"], ".3f", "b")
    r.save("companion/ch16/expected/l_endf_interp.txt")
    st = nd16()["file_stats"]
    r = Report()
    r.table(["file", "lines", "MB", "MF3 sections"],
            [[k, v["lines"], v["bytes"] / 1e6, v["mf3_sections"]] for k, v in st.items() if k != "source"],
            ["s", "d", ".2f", "d"])
    rr = nd16()["resolved_range"]
    ur = nd16()["unresolved_range"]
    r.line()
    r.table(["nuclide", "RRR to eV", "LRF", "URR from eV", "URR to eV"],
            [[k, rr[k]["EH_eV"], rr[k]["LRF"],
              ur[k]["EL_eV"] if k in ur else "-", ur[k]["EH_eV"] if k in ur else "-"]
             for k in rr if k != "source"], ["s", ".4g", "d", ".4g", ".6g"])
    r.save("companion/ch16/expected/l_endf_files.txt")


# --------------------------------------------------------- l_reconstruct
def reconstruct():
    tols, e_lo, e_hi, temps = reg("ch16.recon")
    seeds = [r[0] for r in u238_rows() if e_lo < r[0] < e_hi]
    f = lambda e: float(cap0(e)[0])
    rows = []
    grids = {}
    r0 = res667()
    gam = r0[2] + r0[3]
    for tol in tols:
        e, s = model.linearize(f, e_lo, e_hi, tol, seeds)
        err = model.max_relative_error(f, e, s)
        est = model.lorentz_points_estimate(gam, tol, (e_hi - e_lo) / gam)
        near = np.sum(np.abs(e - r0[0]) < gam / 2)
        rows.append((tol, len(e), err, est, int(near)))
        grids[tol] = (e, s)
    return {"rows": rows, "grids": grids, "gamma": gam, "res": r0,
            "band": (e_lo, e_hi), "peak": f(r0[0])}


def out_reconstruct(d):
    r = Report()
    e0, j, gn, gg = d["res"]
    r.line("U-238 capture, 0 K single-level sum, 1-20 eV: adaptive linearization")
    r.kv("level E0", e0, ".5f", "eV")
    r.kv("Gamma_n, Gamma_gamma", f"{gn * 1e3:.4f}, {gg * 1e3:.3f} meV")
    r.kv("total width Gamma", d["gamma"] * 1e3, ".4f", "meV")
    r.kv("peak capture at E0", d["peak"], ".1f", "b")
    r.line()
    r.table(["tolerance", "points", "max rel error", "estimate", "in core"],
            [list(x) for x in d["rows"]], [".0e", "d", ".2e", ".0f", "d"])
    # one Lorentz line alone, 1/(1 + x^2) with the width of the level, same
    # range and same halving: what the neighbours and the 1/v wing add
    _, e_lo, e_hi, _ = reg("ch16.recon")
    line = lambda e: 1.0 / (1.0 + (2.0 * (e - e0) / d["gamma"]) ** 2)
    rows = []
    for (tol, n, _, est, _) in d["rows"]:
        alone = len(model.linearize(line, e_lo, e_hi, tol, [e0])[0])
        rows.append([tol, est, alone, n, alone / est, n / alone])
    r.line()
    r.line("the same halving on one Lorentz line alone")
    r.table(["tolerance", "estimate", "line alone", "all levels", "alone/est", "all/alone"],
            rows, [".0e", ".0f", "d", "d", ".3f", ".3f"])
    lv = nd16()["resolved_levels"]["U-238"]
    pts = nd16()["processed_points"]["U-238"]
    r.line()
    r.line("a real file: ENDF/B-VIII.0, U-238")
    r.kv("resolved resonances below 20 keV", lv, "d")
    for t, n in pts.items():
        r.kv(f"energy points of the processed file, {t}", n, ",d")
    r.kv("points per resonance at 294 K", pts["294 K"] / lv, ".0f")
    r.save("companion/ch16/expected/l_reconstruct.txt")
    e, s = d["grids"][1.0e-3]
    write_csv("diagrams/data/ch16-reconstruct.csv", ["E_eV", "sigma_b"],
              [[a, b] for a, b in zip(e, s) if 6.4 < a < 7.0])


# ------------------------------------------------------------- l_doppler
def doppler():
    tols, e_lo, e_hi, temps = reg("ch16.recon")
    e0, j, gn, gg = res667()
    one = [[e0, j, gn, gg]]
    f = lambda e: float(m6.slbw_capture(np.atleast_1d(e), one, u238_awr(), 0.0)[0])
    ep, sp = model.linearize(f, 1.0e-3, 60.0, 1.0e-4, [e0])
    awr = u238_awr()
    grid = np.linspace(6.2, 7.15, 191)
    # 0 K peak at E0 itself (the 5 meV display grid misses E0 by 0.72 meV)
    res = {"grid": grid, "s0": np.array([f(x) for x in grid]), "peak0": f(e0)}
    rows = []
    for t in temps:
        ex = model.doppler_exact(grid, ep, sp, awr, t, kb())
        ps = m6.doppler_capture(grid, one, awr, 0.0, t)
        area_e = np.trapezoid(model.doppler_exact(np.linspace(5.0, 8.5, 701), ep, sp, awr, t, kb()),
                              np.linspace(5.0, 8.5, 701))
        rows.append((t, float(ex.max()), float(ps.max()), float(ex[np.argmin(abs(grid - e0))]),
                     m6.doppler_width(e0, t, awr) * 1e3, area_e))
        res[t] = (ex, ps)
    area0 = np.trapezoid([f(x) for x in np.linspace(5.0, 8.5, 70001)], np.linspace(5.0, 8.5, 70001))
    # 1/v invariance with the exact kernel (H-1 capture 1/v)
    s0253 = nd16()["h1_capture_record"]["sigma_b"][10]
    c = s0253 * math.sqrt(0.0253)
    alpha = 0.9991673 / (kb() * 293.6)
    inv = []
    for e in (0.001, 0.0253, 1.0):
        y = math.sqrt(alpha * e)
        sx = model.doppler_one_over_v(c * math.sqrt(alpha), y)
        inv.append((e, c / math.sqrt(e), sx))
    res.update(rows=rows, area0=area0, inv=inv, res=(e0, gn, gg))
    return res


def out_doppler(d):
    r = Report()
    r.line("U-238 6.674 eV capture: exact free-gas kernel vs psi approximation")
    r.table(["T K", "peak exact b", "peak psi b", "at E0 b", "Delta meV", "area b eV"],
            [list(x) for x in d["rows"]], [".1f", ".1f", ".1f", ".1f", ".2f", ".4f"])
    r.kv("0 K peak at E0 (this level only)", d["peak0"], ".1f", "b")
    r.kv("0 K area 5-8.5 eV", d["area0"], ".4f", "b eV")
    r.line()
    r.line("1/v invariance of the exact kernel (H-1 capture, 293.6 K, A = 0.99917)")
    r.table(["E eV", "sigma 0 K b", "broadened b"], [list(x) for x in d["inv"]],
            [".4f", ".6f", ".6f"])
    r.save("companion/ch16/expected/l_doppler.txt")
    rows = []
    t1, t3 = d["rows"][0][0], d["rows"][2][0]
    for i, x in enumerate(d["grid"]):
        rows.append([x, d["s0"][i], d[t1][0][i], d[t3][0][i], d[t3][1][i]])
    write_csv("diagrams/data/ch16-doppler.csv", ["E", "s0", "s294", "s1200", "psi1200"], rows)


# ------------------------------------------------------------- l_urr
def band_data(e_lo, e_hi, t_k=293.6, n=200000):
    """Fine equal-lethargy grid of U-238 capture and total (psi-broadened
    single-level, Ch 8 slbw) in a band."""
    u = np.linspace(math.log(e_lo), math.log(e_hi), n)
    e = np.exp(u)
    res = [[r[0], r[2], r[3]] for r in u238_rows() if r[0] > 0]
    cap, el, _ = m8.slbw(e, res, u238_awr(), u238_radius_fm(), t_k)
    du = np.full(n, u[1] - u[0])
    return e, cap, cap + el, du


def urr():
    e_lo, e_hi, bands, s0s = reg("ch16.ptable")
    e, sc, st, du = band_data(e_lo, e_hi)
    direct = {s0: model.shielded_average(st, sc, du, s0) for s0 in s0s}
    inf = float(np.sum(sc * du) / du.sum())
    rows = []
    tabs = {}
    rows_log = []
    for nb in bands:
        tb = model.probability_table(st, sc, du, nb)
        tabs[nb] = tb
        vals = [model.shielded_average(tb["st"], tb["sc"], tb["p"], s0) for s0 in s0s]
        rows.append([nb] + [v / direct[s] - 1.0 for v, s in zip(vals, s0s)])
        tl = model.probability_table(st, sc, du, nb, log_bands=True)
        tabs[("log", nb)] = tl
        vals = [model.shielded_average(tl["st"], tl["sc"], tl["p"], s0) for s0 in s0s]
        rows_log.append([nb] + [v / direct[s] - 1.0 for v, s in zip(vals, s0s)])
    return {"direct": direct, "inf": inf, "rows": rows, "rows_log": rows_log,
            "s0s": s0s, "tabs": tabs,
            "band": (e_lo, e_hi), "st_min": float(st.min()), "st_max": float(st.max())}


def out_urr(d):
    r = Report()
    lo, hi = d["band"]
    r.line(f"U-238 band {lo:.0f}-{hi:.0f} eV at 293.6 K (resolved levels, NR flux)")
    r.kv("sigma_t range in the band", f"{d['st_min']:.2f} ... {d['st_max']:.0f} b")
    r.kv("infinite-dilution capture", d["inf"], ".4f", "b")
    r.table(["sigma0 b"] + [f"{s:.0f}" for s in d["s0s"]],
            [["direct b"] + [d["direct"][s] for s in d["s0s"]]],
            ["s"] + [".4f"] * len(d["s0s"]))
    r.line()
    r.line("Relative error of the shielded capture, equal-probability bands")
    r.table(["bands"] + [f"{s:.0f}" for s in d["s0s"]], d["rows"],
            ["d"] + ["+.2e"] * len(d["s0s"]))
    r.line()
    r.line("Relative error of the shielded capture, bands equal in ln sigma_t")
    r.table(["bands"] + [f"{s:.0f}" for s in d["s0s"]], d["rows_log"],
            ["d"] + ["+.2e"] * len(d["s0s"]))
    tb = d["tabs"][("log", 4)]
    r.line()
    r.line("Four bands equal in ln sigma_t (probability, sigma_t, sigma_c)")
    r.table(["band", "p", "sigma_t b", "sigma_c b"],
            [[i + 1, tb["p"][i], tb["st"][i], tb["sc"][i]] for i in range(4)],
            ["d", ".4f", ".3f", ".4f"])
    r.save("companion/ch16/expected/l_urr.txt")


# ------------------------------------------------------------- l_groups
def groups():
    lo, hi = reg("ch16.bondarenko_group")
    s0s = [1.0e1, 3.0e1, 1.0e2, 3.0e2, 1.0e3, 3.0e3, 1.0e4, 1.0e5]
    temps = [293.6, 600.0, 1200.0]
    table = {}
    for t in temps:
        e, sc, st, du = band_data(lo, hi, t, 100000)
        inf = float(np.sum(sc * du) / du.sum())
        table[t] = (inf, [model.bondarenko_f(st, sc, du, s0) for s0 in s0s])
    s_test = reg("ch16.sigma0_test")
    e, sc, st, du = band_data(lo, hi, 293.6, 100000)
    f_direct = model.bondarenko_f(st, sc, du, s_test)
    f_interp = model.interp_table_lnsigma0(s0s, table[293.6][1], s_test)
    # linear interpolation in sigma0 instead of ln sigma0
    f_lin = float(np.interp(s_test, s0s, table[293.6][1]))
    f_loglog = model.interp_table_lnsigma0(s0s, table[293.6][1], s_test, log_f=True)
    return {"f_loglog": f_loglog, "table": table, "s0s": s0s, "temps": temps, "group": (lo, hi),
            "s_test": s_test, "f_direct": f_direct, "f_interp": f_interp, "f_lin": f_lin}


def out_groups(d):
    r = Report()
    lo, hi = d["group"]
    r.line(f"U-238 capture, group {lo:g}-{hi:g} eV: Bondarenko factors f(sigma0, T)")
    r.table(["sigma0 b"] + [f"{t:.0f} K" for t in d["temps"]],
            [[s] + [d["table"][t][1][i] for t in d["temps"]] for i, s in enumerate(d["s0s"])],
            [".0f"] + [".4f"] * 3)
    r.table(["inf. dil. b"] + [f"{t:.0f} K" for t in d["temps"]],
            [["sigma_inf"] + [d["table"][t][0] for t in d["temps"]]], ["s"] + [".4f"] * 3)
    r.line()
    r.kv("test dilution sigma0", d["s_test"], ".0f", "b")
    r.kv("f direct", d["f_direct"], ".5f")
    r.kv("f interpolated in ln sigma0", d["f_interp"], ".5f")
    r.kv("f interpolated in sigma0", d["f_lin"], ".5f")
    r.kv("f, ln f linear in ln sigma0", d["f_loglog"], ".5f")
    r.save("companion/ch16/expected/l_groups.txt")


def main(only=None):
    if only:
        globals()["out_" + only](globals()[only]()) if only not in ("chain", "endf") else globals()["out_" + only]()
        return
    out_chain()
    out_endf()
    out_reconstruct(reconstruct())
    out_doppler(doppler())
    out_urr(urr())
    out_groups(groups())


if __name__ == "__main__":
    import sys
    main(sys.argv[1] if len(sys.argv) > 1 else None)
