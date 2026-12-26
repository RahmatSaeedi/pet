"""Lessons sec-ch26-f-single, -f-trap, -f-pair, -f-array: the flux around a target.
F_inc = 1/(1 + P r) with the return number r of l_return.py (eq-ch26-finc), checked by a
transport Monte Carlo of the reversed problem; the diffusion (Robin) value and where it
fails; neighbours by a small linear system (eq-ch26-array); a finite-difference trap
(eq-ch26-fd-face) with the same incident flux for a single target.

    python companion/ch26/l_depression.py
"""
from __future__ import annotations

import math

import numpy as np
from scipy.special import k0, k1

import l_thermal
from common import (BARN, Report, ch10_ratio_table, ch10_sigma_eff, element_xs, lattice_cell_cm, lu_pellet_xs,
                    model, n_density, atomic_weight, data, return_number, save, t26, water_two_group, write_csv)

W = water_two_group()
D2, SA2, L2 = W["D2"], W["Sa2"], W["L2"]


def p_of(shape: str, radius: float, sa: float, ss: float) -> tuple[float, float]:
    """(P_abs, G) at 2200 m/s of a body with every absorber and scatterer."""
    st = sa + ss
    pa = model.p_absorb(model.p_collide(shape, radius, st), sa / st, st * model.mean_chord(shape, radius))
    return pa, pa / (sa * model.mean_chord(shape, radius))


def p_of_lu(radius: float, enrichment: float = 0.80) -> tuple[float, float, float]:
    lx = lu_pellet_xs(enrichment)
    pa, g = p_of("cyl", radius, lx["sa"], lx["ss"])
    return lx["sa"], pa, g


def teo2_xs() -> tuple[float, float]:
    rho = (float(data.nuclear()["data_ch23"]["materials"]["TeO2"]["density"]["value"])
           * float(data.reg("ch23.targets")["TeO2"]["rel_density"]))
    n = n_density(rho, atomic_weight("Te") + 2 * atomic_weight("O"))
    return tuple(n * (element_xs("Te", q) + 2 * element_xs("O", q)) * BARN for q in ("sigma_a", "sigma_s_bound"))


def conductance(radius: float, p_abs: float) -> float:
    return model.surface_conductance(p_abs, return_number(radius),
                                     model.return_number_diffusion(radius, D2, L2))


def trap_calibration(h: float = 0.05):
    """Source S such that the FD trap average equals Chapter 10's 4.891 (fuel = 1), edge 2.656."""
    c = t26("trap_fd")
    w, hgt = c["domain_cm"]
    edge, avg = c["edge_over_fuel_avg"], c["avg_over_fuel_avg"]
    a0 = np.nanmean(model.fd_trap(w, hgt, h, D2, SA2, 0.0, edge)[2])
    a1 = np.nanmean(model.fd_trap(w, hgt, h, D2, SA2, SA2, edge)[2])
    return SA2 * (avg - a0) / (a1 - a0)          # the problem is linear in S


def trap_field(s_src: float, targets=(), h: float = 0.05, extra_sa: float = 0.0):
    c = t26("trap_fd")
    w, hgt = c["domain_cm"]
    return model.fd_trap(w, hgt, h, D2, SA2 + extra_sa, s_src, c["edge_over_fuel_avg"], targets)


def layouts() -> dict:
    sp = float(t26("layouts")["spacing_cm"])
    return {1: [(0.0, 0.0)],
            4: [(-sp / 2, -sp / 2), (sp / 2, -sp / 2), (-sp / 2, sp / 2), (sp / 2, sp / 2)],
            9: [(i * sp, j * sp) for j in (-1, 0, 1) for i in (-1, 0, 1)]}


def trap_layout(s_src: float, field0, radius: float, sa: float, pa: float, pts, h: float = 0.05) -> dict:
    """Rates of targets at pts (from the trap centre): per thin atom in the undisturbed flux AT
    ITS PLACE, and the mean thermal flux of the water left in the trap over its empty value."""
    cw, ch = t26("trap_fd")["domain_cm"]
    x, y, phi_u, _ = field0
    g = conductance(radius, pa)
    pos = [(cw / 2 + a, ch / 2 + b) for a, b in pts]
    _, _, phi, ab = trap_field(s_src, [(a, b, radius, g) for a, b in pos], h=h)
    loc = [float(np.nanmean(phi_u[(abs(x[:, None] - a) < 0.15) & (abs(y[None, :] - b) < 0.15)])) for a, b in pos]
    rate = [a_ / (sa * math.pi * radius ** 2 * l_) for a_, l_ in zip(ab, loc)]
    mean0 = float(np.nanmean(phi_u))
    full = np.where(np.isnan(phi), 0.0, phi)     # targets count as zero flux only in their own area
    n_in = int(np.isnan(phi).sum())
    return dict(rate=rate, local=[l_ / mean0 for l_ in loc],
                mean_ratio=float(full.sum() / (phi.size - n_in)) / mean0, phi=phi)


def main() -> None:
    # ---------------------------------------------------------------- single
    rep = Report()
    rep.line("Water constants of the thermal group (Chapter 10)")
    rep.kv("D", D2, ".5f", "cm")
    rep.kv("Sigma_a", SA2, ".6f", "1/cm")
    rep.kv("L = sqrt(D/Sigma_a)", L2, ".4f", "cm")
    rep.kv("transport mean free path 3 D", 3 * D2, ".4f", "cm")
    rep.line()
    rep.line("F_inc = 1/(1 + P r) of teaching bodies, 2200 m/s, against the Monte Carlo of")
    rep.line("the reversed problem (born inside, not absorbed inside); infinite cylinders")
    bd = l_thermal.bodies()
    cases = []
    for nm in ("Au wire R 0.25 mm", "Co wire R 0.5 mm", "Cu rod R 1.5 mm"):
        cases.append((nm, bd[nm]["size"], bd[nm]["sa"], bd[nm]["ss"]))
    for en, r in ((0.60, 0.04), (0.80, 0.04), (0.80, 0.3), (0.80, 0.6)):
        lx = lu_pellet_xs(en)
        cases.append((f"Lu2O3 {en:.0%}, R {10 * r:g} mm", r, lx["sa"], lx["ss"]))
    cases.append(("TeO2, R 6 mm", 0.6, *teo2_xs()))
    n = int(t26("bodies")["mc_n"])
    rng = np.random.default_rng(int(t26("bodies")["mc_seed"]))
    rows, csvr = [], []
    for nm, r, sa, ss in cases:
        pa, g = p_of("cyl", r, sa, ss)
        f = model.incident_factor(pa, return_number(r))
        f_rob = 1.0 / (1.0 + pa * model.return_number_diffusion(r, D2, L2))
        surv = model.mc_born_inside([(0.0, 0.0)], r, math.inf, np.full(n, sa), np.full(n, ss), True, D2, SA2, rng)
        rows.append([nm, pa, g, return_number(r), f, g * f, float(surv.mean()), f_rob])
        csvr.append([r, pa, g * f, float(surv.mean()), g * f_rob])
    rep.table(["body", "P", "G", "r", "F_inc", "G F", "MC", "F Robin"], rows,
              ["", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    rep.kv("histories per body (standard error below 0.0011)", n, "d")
    rep.line("F Robin above 1 is impossible: a sink cannot raise the flux. Diffusion")
    rep.line("fails for bodies thinner than the transport mean free path.")
    write_csv("single", ["R", "P", "chain", "mc", "robin"], csvr)
    save(rep, "l_single")

    # ---------------------------------------------------------------- FD check
    rep = Report()
    rep.line("Finite differences vs the closed form (26 x 26 cm water, uniform source,")
    rep.line("far flux 1; R = 0.7 cm, h = 0.05 cm; Robin conductance on both sides)")
    rows = []
    for p in (0.1, 0.5, 0.9):
        g = p / (2.0 * (2.0 - p))
        _, _, _, ab = model.fd_trap(26.0, 26.0, 0.05, D2, SA2, SA2, 1.0, [(13.0, 13.0, 0.7, g)])
        f = model.depression_cyl(0.7, p, D2, L2)
        an = 2 * math.pi * 0.7 * g * f
        rows.append([p, f, an, ab[0], 100 * (ab[0] / an - 1)])
    rep.table(["P", "phi_s/phi_0", "A closed", "A FD", "diff %"], rows, [".1f", ".4f", ".5f", ".5f", "+.2f"])
    rep.line("A = absorption per unit length, flux 1 far away (cm per unit flux)")
    save(rep, "l_fdcheck")

    # ---------------------------------------------------------------- trap
    c = t26("trap_fd")
    px, py = lattice_cell_cm()
    s_src = trap_calibration()
    rep = Report()
    rep.line(f"Trap = lattice cell {px} x {py} cm; thermal diffusion, edge 2.656 fixed,")
    rep.line("source fitted to the average 4.891 of Chapter 10 (fuel average = 1)")
    tab = ch10_ratio_table()
    rep.kv("Chapter 10 (fresh fuel): trap centre", tab["trap_centre"], ".3f")
    rep.kv("Chapter 10: trap average", tab["trap_avg"], ".3f")
    rep.kv("Chapter 10: fuel inner edge", tab["fuel_inner_edge"], ".3f")
    rows = []
    for h in c["mesh_study_cm"]:
        x, y, phi, _ = trap_field(s_src, h=h)
        i, j = phi.shape[0] // 2, phi.shape[1] // 2
        rows.append([h, phi[i - 1:i + 1, j - 1:j + 1].mean(), float(np.nanmean(phi))])
    rep.table(["h cm", "centre", "average"], rows, [".2f", ".4f", ".4f"])
    rep.kv("centre/average: this model", rows[-1][1] / rows[-1][2], ".3f")
    rep.kv("centre/average: Chapter 10 cylinder", tab["trap_centre"] / tab["trap_avg"], ".3f")
    from common import ch10_handover
    rep.kv("centre/average: ANL (start of cycle)", ch10_handover("anl.bol.phi2.trap_centre.axial_avg")
           / ch10_handover("anl.bol.phi2.trap_vol_avg.axial_avg"), ".3f")
    rep.line()
    s_eff = ch10_sigma_eff()
    rep.line(f"Added absorption spread over the whole trap; Chapter 10: Sigma_eff = {s_eff}")
    phi0 = trap_field(s_src, h=0.1)[2]
    a0 = float(np.nanmean(phi0))
    rows = []
    for ds in (0.002, 0.01, 0.02, 0.05):
        phi = trap_field(s_src, h=0.1, extra_sa=ds)[2]
        rows.append([ds, float(np.nanmean(phi)) / a0, 1.0 / (1.0 + ds / s_eff)])
    rep.table(["dSigma_a", "FD mean ratio", "1/(1+dS/S_eff)"], rows, [".3f", ".4f", ".4f"])
    rep.line("the FD trap keeps its edge flux fixed: neutrons that the target takes from the")
    rep.line("fuel are not missed there, so its loss is the smaller one")
    save(rep, "l_trap")
    x, y, phi, _ = trap_field(s_src, h=0.1)
    nx, ny = phi.shape
    f0 = trap_field(s_src, h=0.05)
    prof = {}
    for nm, rad in (("small", 0.1), ("big", 0.6)):
        sa, pa, _ = p_of_lu(rad)
        prof[nm] = trap_layout(s_src, f0, rad, sa, pa, [(0.0, 0.0)])["phi"]
    mid = f0[2].shape[1] // 2
    mean0 = float(np.nanmean(f0[2]))
    write_csv("trap-profile", ["x", "empty", "small", "big"],
              [[float(f0[0][i] - px / 2), float(f0[2][i, mid] / mean0),
                float(np.nan_to_num(prof["small"][i, mid]) / mean0), float(np.nan_to_num(prof["big"][i, mid]) / mean0)]
               for i in range(f0[2].shape[0])])

    # ---------------------------------------------------------------- pair
    rep = Report()
    rep.line("Two equal cylinders at centre distance d in infinite water")
    rep.line("(1 + P r) x + P r12 x = 1,  r12 = R K0(d/L)/(4 D); Lu2O3 80 %, R = 6 mm")
    sa, pa, g = p_of_lu(0.6)
    r6 = return_number(0.6)
    one = model.incident_factor(pa, r6)
    rep.kv("P, r of the single rod", f"{pa:.4f}, {r6:.4f}", "")
    rows = []
    np_ = 600000
    dist = (1.5, 2.2, 3.0, 4.5, 7.0, 12.0)
    f_one, got = model.mc_shadow(0.6, [(d, 0.0) for d in dist] + [(0.0, 2.2), (2.2, 2.2)], D2, SA2, np_, np.random.default_rng(26))
    err = 0.0
    for i, d in enumerate(dist):
        two = float(model.solve_incident([(0.0, 0.0), (d, 0.0)], 0.6, pa, r6, D2, L2)[0])
        w = float(got[:, i].mean())
        err = max(err, 100 * math.sqrt(w * (1 - w) / len(got)))
        rows.append([d, k0(d / L2), model.return_pair(0.6, d, D2, L2), two, 100 * (two / one - 1), -100 * w])
    four = float(np.mean(model.solve_incident(layouts()[4], 0.6, pa, r6, D2, L2))) / one
    four_mc = 1.0 - float((got[:, 1] | got[:, 6] | got[:, 7]).mean())
    rep.table(["d cm", "K0(d/L)", "r12", "F pair", "change %", "MC change %"], rows,
              [".1f", ".4f", ".4f", ".4f", "+.1f", "+.1f"])
    rep.line("change: base = the single rod. Monte Carlo: histories start on the side of")
    rep.line("the rod and count if they never come back; the shadow is the share of them")
    rep.line(f"that crossed the place of the neighbour ({np_} histories; error {err:.2f})")
    rep.kv("F_inc of the single rod: chain", one, ".4f")
    rep.kv("F_inc of the single rod: Monte Carlo (black)", f_one, ".4f")
    rep.kv("four rods, 2 x 2, 2.2 cm, over one: system", four, ".4f")
    rep.kv("four rods, 2 x 2, 2.2 cm, over one: Monte Carlo", four_mc, ".4f")
    write_csv("pair", ["d", "chain", "mc"], [[r_[0], r_[4], r_[5]] for r_ in rows])
    write_csv("pair-line", ["d", "chain"], [[float(d), 100 * (float(model.solve_incident(
        [(0.0, 0.0), (d, 0.0)], 0.6, pa, r6, D2, L2)[0]) / one - 1)] for d in np.linspace(1.3, 12.5, 50)])
    save(rep, "l_pair")

    # ---------------------------------------------------------------- array
    rep = Report()
    lay, lays = t26("layouts"), layouts()
    rep.line("1, 4 and 9 Lu2O3 rods (80 %) in the trap (finite differences, h = 0.05 cm)")
    rep.line("rate = capture per atom over a thin atom at the same place in the empty trap")
    rows, csv_rows = [], []
    for rad in lay["radii_cm"]:
        sa, pa, gg = p_of_lu(rad)
        f1 = model.incident_factor(pa, return_number(rad))
        base = None
        for k in lay["n"]:
            q = trap_layout(s_src, f0, rad, sa, pa, lays[k])
            inf = float(np.mean(model.solve_incident(lays[k], rad, pa, return_number(rad), D2, L2)))
            mean = float(np.mean(q["rate"]))
            base = base or mean
            rows.append([rad, pa, k, mean, mean / base, inf / f1, q["mean_ratio"], min(q["rate"]), max(q["rate"])])
            csv_rows.append([rad, k, mean / base, inf / f1])
    rep.table(["R cm", "P", "N", "rate", "rel N=1", "inf water", "trap mean", "min", "max"], rows,
              [".2f", ".3f", ".0f", ".4f", ".4f", ".4f", ".4f", ".4f", ".4f"])
    rep.line("rel N=1: mean over the N rods, base the single rod at the centre")
    rep.line("inf water: the same layout by the linear system in infinite water")
    rep.line("trap mean: thermal flux of the water left in the trap over the empty trap")
    rep.line()
    q = trap_layout(s_src, f0, 0.6, *p_of_lu(0.6)[:2], lays[9])
    rep.line("place factor (flux at the place over the trap mean, empty trap)")
    rep.kv("centre", q["local"][4], ".3f")
    rep.kv("2.2 cm to the side", q["local"][3], ".3f")
    rep.kv("corner of the 3 x 3", q["local"][0], ".3f")
    q4 = trap_layout(s_src, f0, 0.1, *p_of_lu(0.1)[:2], lays[4])
    rep.kv("each place of the 2 x 2", q4["local"][0], ".3f")
    write_csv("array", ["R", "N", "trap", "inf"], csv_rows)
    save(rep, "l_array")


if __name__ == "__main__":
    main()
