"""Chapter 17 lesson d: where correlations come from (shared errors, the
common nu-bar systematic of the IAEA standards), group covariances and
their collapse, and the covariance of the twelve slab parameters built
from independent components (A-321).

Outputs: expected/l_shared.txt, l_components.txt, l_parcov.txt."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model
from homayoun import data
from homayoun.report import Report


def shared_toy():
    t = c.R("ch17.shared_toy")
    uo, uc = t["u_own"], t["u_common"]
    C = np.array([[uo ** 2 + uc ** 2, uc ** 2], [uc ** 2, uo ** 2 + uc ** 2]])
    w = np.array([0.5, 0.5])
    return uo, uc, C, model.sandwich(w, C), model.sandwich(w, np.diag(np.diag(C)))


def nubar_corr():
    nx = data.nuclear()
    nu5 = nx["neutron_xs"]["fission"]["U-235"]["nu_bar_thermal"]
    pu9 = nx["lattice_ch09"]["Pu-239"]["nu_bar_thermal"]
    s = nx["uncertainty_ch17"]["nubar_unrecognized_systematic"]["value"]
    u5 = nu5["std2017_unc"] / nu5["std2017"]
    u9 = pu9["unc"] / pu9["value"]
    return u5, u9, s, s * s / (u5 * u9)


def collapse():
    t = c.R("ch17.collapse_toy")
    C = model.cov_from_sd_corr(t["sd"], t["corr"])
    w = np.array(t["w"])
    return t, C, model.sandwich(w, C), model.sandwich(w, np.diag(np.diag(C)))


def main():
    uo, uc, C, var_m, var_ind = shared_toy()
    u5, u9, s, r59 = nubar_corr()
    r = Report()
    r.line("two measurements, own 1 sd u_o, shared normalisation u_c:")
    r.kv("u_o, u_c (%)", f"{100 * uo:.2f}  {100 * uc:.2f}")
    r.kv("sd of each (%)", 100 * math.sqrt(C[0, 0]), ".4f")
    r.kv("correlation r", C[0, 1] / C[0, 0], ".4f")
    r.kv("sd of the mean, true (%)", 100 * math.sqrt(var_m), ".4f")
    r.kv("sd of the mean, r = 0 assumed (%)", 100 * math.sqrt(var_ind), ".4f")
    r.kv("floor = u_c (%)", 100 * uc, ".4f")
    r.line()
    r.line("nu-bar (thermal), IAEA standards 2017, common 0.4 %:")
    r.kv("u(nu) U-235, Pu-239 (%)", f"{100 * u5:.4f}  {100 * u9:.4f}")
    r.kv("common systematic (%)", 100 * s, ".2f")
    r.kv("implied correlation U-235/Pu-239", r59, ".4f")
    t, Cc, var_c, var_ci = collapse()
    r.line()
    r.line("collapse of three fine groups to one (shares w):")
    r.kv("fine sd (%)", "  ".join(f"{100 * x:.1f}" for x in t["sd"]))
    r.kv("weights w", "  ".join(f"{x:.2f}" for x in t["w"]))
    r.kv("broad-group sd (%), with corr.", 100 * math.sqrt(var_c), ".4f")
    r.kv("broad-group sd (%), corr. ignored", 100 * math.sqrt(var_ci), ".4f")
    r.save("companion/ch17/expected/l_shared.txt")

    sh = c.thermal_shares()
    comps = c.components()
    r = Report()
    r.line("thermal absorption shares of the LEU plate cell (flat flux,")
    r.line("Chapter 9 thermal cell):")
    r.table(["part", "share"], [[k, v] for k, v in sh.items()], ["s", ".4f"])
    r.kv("sum", sum(sh.values()), ".4f")
    r.line()
    r.line("independent components, relative 1 sd (%), and what they move:")
    rows = []
    for comp in comps:
        moved = ", ".join(f"{k.split()[1]}{'' if k.startswith('fuel') else 'w'}"
                          f"x{v:.3g}" if v != 1 else
                          f"{k.split()[1]}{'' if k.startswith('fuel') else 'w'}"
                          for k, v in comp["J"].items())
        rows.append([comp["name"][:30], comp["tag"], 100 * comp["u"], moved[:30]])
    r.table(["component", "tag", "u %", "moves (w = water)"], rows,
            ["s", "s", ".3f", "s"])
    r.save("companion/ch17/expected/l_components.txt")

    C = c.covariance()
    sd, Rm = model.corr_from_cov(C)
    r = Report()
    r.line("relative covariance of the twelve parameters, C = J U J^T:")
    r.table(["parameter", "sd %"], [[l, 100 * s_] for l, s_ in zip(c.LABELS, sd)],
            ["s", ".3f"])
    r.line("non-zero correlations (i < j):")
    pairs = [[c.LABELS[i], c.LABELS[j], Rm[i, j]]
             for i in range(c.NP) for j in range(i + 1, c.NP) if abs(Rm[i, j]) > 1e-12]
    r.table(["parameter i", "parameter j", "r_ij"], pairs, ["s", "s", "+.4f"])
    w = np.linalg.eigvalsh(C)
    r.kv("smallest / largest eigenvalue", f"{w.min():.3e}  {w.max():.3e}")
    r.save("companion/ch17/expected/l_parcov.txt")


if __name__ == "__main__":
    main()
