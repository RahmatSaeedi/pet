"""Lessons 15-d: bank S-curve and critical position, differential worth,
rods and the axial power shape.

Outputs l_curve.txt, l_diff.txt, l_axial.txt; plot data ch15-scurve*.csv,
ch15-axial.csv. The exact axial curve is Chapter 11's 1-D axial two-group
model (companion/ch11/l_scurve.py), loaded and re-used, not rebuilt.
"""
from __future__ import annotations

import numpy as np

from common import R, BETA, model, cores, Report, write_csv, ch11_modules
from homayoun.chapters import load


def anl():
    t = R("hrr_control15.rod_positions_leu")
    return t


def axial_exact():
    """Ch 11 axial model: exact worth vs depth, normalised over the ACTIVE
    fuel (depth 8 -> 68 cm from the upper extrapolated boundary)."""
    ls = load(11, "l_scurve")
    with ch11_modules():
        k2d, b2, Ht, s0, rows, full = ls.solve()
    H, delta = cores.c11.axial()
    z = np.array([z for z, _, _ in rows])
    w = np.array([e for _, e, _ in rows])
    w8 = np.interp(delta, z, w)
    w68 = np.interp(delta + H, z, w)
    return ls, k2d, b2, z, (w - w8) / (w68 - w8)


def main():
    H, delta = cores.c11.axial()
    t = anl()
    tot = t["rel_out_pct"][0]
    # ---------------------------------------------------------------- curve
    ls, k2d, b2, zex, fex = axial_exact()
    r = Report()
    r.kv("active height H, extrapolation delta", f"{H:.0f}, {delta:.0f} cm")
    r.kv("ANL 3D bank worth (rods out -> in)", tot / 100, ".4f")
    r.kv("same in dollars", tot / 100 / BETA, ".2f", "$")
    rows = []
    for w, h, rel in zip(t["withdrawn_pct"], t["tip_height_cm"], t["rel_out_pct"]):
        za = H - h                                   # inserted depth into the fuel
        f_anl = rel / tot
        f_sin = model.active_fraction(za, H, delta)
        f_ex = float(np.interp(delta + za, zex, fex)) + 0.0
        f_ex = 0.0 if abs(f_ex) < 5e-4 else f_ex
        rows.append([w, h, za, f_anl, f_sin, f_ex])
    r.table(["withdrawn %", "tip cm", "inserted cm", "ANL 3D", "sin^2",
             "Ch 11 axial"], rows, [".0f", ".1f", ".1f", ".3f", ".3f", ".3f"])
    r.line()
    rho_out = t["rho_pct"][-1] / 100
    f_need = rho_out / (tot / 100)
    z_sin = model.depth_for_fraction(f_need, H, delta)
    # ANL: interpolate rho between the bracketing positions
    rho = t["rho_pct"]
    wp = t["withdrawn_pct"]
    i = next(j for j in range(len(rho) - 1) if rho[j] <= 0 < rho[j + 1])
    w_crit = wp[i] + (wp[i + 1] - wp[i]) * (0 - rho[i]) / (rho[i + 1] - rho[i])
    r.kv("excess with rods out (ANL 3D)", rho_out, ".4f")
    r.kv("fraction of bank worth to insert", f_need, ".4f")
    r.kv("sin^2: critical insertion", z_sin, ".2f", "cm")
    r.kv("sin^2: critical, % withdrawn", 100 * (1 - z_sin / H), ".1f", "%")
    r.kv("ANL table, linear interpolation", w_crit, ".1f", "% withdrawn")
    r.kv("ANL text", R("hrr_control15.critical_withdrawn_pct_leu"), ".0f", "% withdrawn")
    r.save("companion/ch15/expected/l_curve.txt")
    zz = np.linspace(0, H, 61)
    write_csv("diagrams/data/ch15-scurve.csv", ["za", "sin2", "axial"],
              [[z, model.active_fraction(z, H, delta),
                float(np.interp(delta + z, zex, fex))] for z in zz])
    write_csv("diagrams/data/ch15-scurve-anl.csv", ["za", "frac"],
              [[row[2], row[3]] for row in rows])

    # ---------------------------------------------------------------- differential
    r = Report()
    h = t["tip_height_cm"]
    rel = t["rel_out_pct"]
    drows = []
    for j in range(len(h) - 1):
        dz = h[j + 1] - h[j]
        d = (rel[j] - rel[j + 1]) / 100 / dz             # worth per cm of withdrawal
        drows.append([f"{h[j]:.1f}-{h[j + 1]:.1f}", 0.5 * (h[j] + h[j + 1]), d * 1e5,
                      d / BETA * 100])
    r.line("ANL 3D table: worth per cm of rod travel (finite differences)")
    r.table(["tip interval cm", "mid cm", "pcm/cm", "cents/cm"], drows,
            ["s", ".1f", ".1f", ".2f"])
    mean = tot / 100 / H
    r.kv("mean over the 60 cm", mean * 1e5, ".1f", "pcm/cm")
    r.kv("sin^2 law, peak differential", 2 * tot / 100 / (H + 2 * delta)
         / (model.sin2_fraction(delta + H, H + 2 * delta)
            - model.sin2_fraction(delta, H + 2 * delta)) * 1e5, ".1f", "pcm/cm")
    r.line()
    kf = R("hrr_safety11.diff_fresh_keff")
    kb = R("hrr_safety11.rods_bol_keff")[:2]
    for lab, (k1, k2) in (("fresh LEU core", kf), ("BOL LEU core", kb)):
        r.kv(f"{lab}: k out, k in", f"{k1:.5f}, {k2:.5f}")
        r.kv(f"{lab}: dk", k1 - k2, ".5f")
        r.kv(f"{lab}: k_out x k_in", k1 * k2, ".5f")
        r.kv(f"{lab}: worth 1/k_in - 1/k_out", model.drho(k2, k1), ".5f")
    r.save("companion/ch15/expected/l_diff.txt")

    # ---------------------------------------------------------------- axial shape
    with ch11_modules():
        core = ls.mean_fuel()
    f = R("ch11.axial_rod_area_fraction")
    dsa = tuple(f * d for d in R("ch11.rod_dsa"))
    rod = cores.m11.add_absorption(core, dsa, "rodded")
    r = Report()
    r.kv("chopped cosine mean (H 60, delta 8)", model.chopped_cosine_mean(H, delta), ".4f")
    r.kv("peak / mean = 1 / mean", 1 / model.chopped_cosine_mean(H, delta), ".4f")
    r.kv("ANL fixed axial factor", R("hrr_control15.axial_peak_cosine"), ".2f")
    r.line()
    arows, prof = [], {}
    for wpct in [100, 85, 67, 50, 33, 20, 0]:
        za = H * (1 - wpct / 100)
        depth = delta + za if za > 0 else 0.0
        m, Ht = ls.axial_mesh(core, rod, depth, b2)
        s = cores.m11.solve(m, False)
        mesh = s["mesh"]
        n = mesh.n
        x = mesh.xc()
        pw = sum(np.array([mesh.mats[k].sf[g] for k in mesh.imat.ravel()])
                 * s["phi"][g * n:(g + 1) * n] for g in range(2))
        act = (x > delta) & (x < Ht - delta)
        pa, xa = pw[act], x[act] - delta              # height above the fuel bottom
        pk = pa.max() / pa.mean()
        arows.append([wpct, za, s["k"], pk, pk / (1 / model.chopped_cosine_mean(H, delta)),
                      xa[pa.argmax()]])
        prof[wpct] = (xa, pa / pa.mean())
    r.line("1-D axial model, four rods smeared over the core")  # A-210
    r.table(["withdrawn %", "inserted cm", "k", "peak/mean", "x cosine",
             "peak height cm"], arows, [".0f", ".1f", ".5f", ".3f", ".3f", ".1f"])
    r.kv("ANL: extra factor at 50 % out", R("hrr_control15.axial_peak_rods50_factor"), ".2f")
    pd = R("hrr_control15.peak_power_density_leu")
    r.kv("ANL Table 22, SFE-1 50 % / 100 %", pd["SFE-1"]["rods50"] / pd["SFE-1"]["rods100"], ".3f")
    r.kv("ANL Table 22, CFE-1 50 % / 100 %", pd["CFE-1"]["rods50"] / pd["CFE-1"]["rods100"], ".3f")
    # downflow: share of the plate power given to the water above the peak
    for wpct in (100, 50):
        xa_, pa_ = prof[wpct]
        ip = int(np.argmax(pa_))
        r.kv(f"power share above the peak, {wpct} % out", pa_[ip:].sum() / pa_.sum(), ".3f")
    r.save("companion/ch15/expected/l_axial.txt")
    xa = prof[100][0]
    write_csv("diagrams/data/ch15-axial.csv", ["x", "p100", "p67", "p50", "p33"],
              [[x, prof[100][1][j], prof[67][1][j], prof[50][1][j], prof[33][1][j]]
               for j, x in enumerate(xa)])


if __name__ == "__main__":
    main()
