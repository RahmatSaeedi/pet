"""Chapter 17 lesson e: adjoint sensitivities on the Homayoun teaching slab
(A-320): k (Ch 11 formula), a fixed-source toy problem, generalized
perturbation theory for the trap flux per fission, and the worth of a
trap target; each with the sandwich rule and the covariance of A-321.

Outputs: expected/l_k.txt, l_fixed.txt, l_gpt.txt, l_worth.txt;
plot data diagrams/data/ch17-sens.csv, ch17-gamma.csv."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model
from homayoun.report import Report, write_csv


def budget_rows(S, C, labels=None):
    """Per-parameter contribution to the variance: S_i (C S)_i, its share."""
    labels = c.LABELS if labels is None else labels
    CS = C @ S
    var = float(S @ CS)
    return [[lab, S[i], 100 * math.sqrt(C[i, i]), 100 * S[i] * math.sqrt(C[i, i]),
             S[i] * CS[i] / var] for i, lab in enumerate(labels)], var


def fixed_toy():
    t = c.R("ch17.fixed_toy")
    A = np.array([[t["sa1"] + t["c"], -t["c"]], [-t["c"], t["sa2"] + t["c"]]])
    b = np.array([t["S"], 0.0])
    cv = np.array([0.0, t["sd"]])
    x = np.linalg.solve(A, b)
    y = model.fixed_source_adjoint(A, cv)
    return t, A, b, cv, x, y


def worth(sol0, sol1):
    return 1.0 / sol0["k"] - 1.0 / sol1["k"]


def main():
    C = c.covariance()
    sol = c.base()
    Sk = c.sens_k()
    Skd = c.direct_sens(lambda s: s["k"])
    r = Report()
    r.kv("slab k", sol["k"], ".5f")
    r.kv("mesh cells, unknowns", f"{sol['mesh'].n}  {2 * sol['mesh'].n}")
    r.line("S_k: adjoint (one forward + one adjoint) vs re-solved (+-1 %):")
    r.table(["parameter", "adjoint", "re-solved"],
            [[l, a, b] for l, a, b in zip(c.LABELS, Sk, Skd)],
            ["s", "+.4f", "+.4f"])
    r.kv("sum of the two nu Sigma_f", Sk[4] + Sk[5], "+.6f")
    rows, var = budget_rows(Sk, C)
    r.line()
    r.line("uncertainty budget of k (relative, %):")
    r.table(["parameter", "S", "u %", "S u %", "share"], rows,
            ["s", "+.4f", ".3f", "+.3f", "+.3f"])
    r.kv("u(k), full covariance (%)", 100 * math.sqrt(var), ".4f")
    r.kv("u(k), correlations ignored (%)",
         100 * math.sqrt(model.sandwich(Sk, np.diag(np.diag(C)))), ".4f")
    r.kv("u(k) in pcm of k", 1e5 * math.sqrt(var), ".0f")
    r.save("companion/ch17/expected/l_k.txt")

    t, A, b, cv, x, y = fixed_toy()
    r = Report()
    r.line("two-cell fixed-source toy: A x = b, R = c . x")
    r.kv("A row 1", f"{A[0, 0]:.3f}  {A[0, 1]:.3f}")
    r.kv("A row 2", f"{A[1, 0]:.3f}  {A[1, 1]:.3f}")
    r.kv("x (flux in cells 1, 2)", f"{x[0]:.5f}  {x[1]:.5f}")
    R0 = float(cv @ x)
    r.kv("R = c2 x2", R0, ".6f")
    r.kv("adjoint y (A^T y = c)", f"{y[0]:.5f}  {y[1]:.5f}")
    r.kv("check y . b = R", float(y @ b), ".6f")
    r.line("relative sensitivities of R, adjoint vs re-solved (+-1 %):")
    rows = []
    for name, which in (("Sigma_a1", (0, 0)), ("Sigma_a2", (1, 1)), ("zeta", "c"),
                        ("S", "S")):
        dA = np.zeros((2, 2))
        db = np.zeros(2)
        if which == "c":
            dA = t["c"] * np.array([[1.0, -1.0], [-1.0, 1.0]])
        elif which == "S":
            db = b.copy()
        else:
            dA[which] = A[which] - (t["c"] if which[0] == which[1] else 0.0)
        S_adj = model.fixed_source_dR(y, x, dA, db) / R0
        Rp = float(cv @ np.linalg.solve(A + 0.01 * dA, b + 0.01 * db))
        Rm = float(cv @ np.linalg.solve(A - 0.01 * dA, b - 0.01 * db))
        rows.append([name, S_adj, (Rp - Rm) / (0.02 * R0)])
    r.table(["parameter", "adjoint", "re-solved"], rows, ["s", "+.5f", "+.5f"])
    r.save("companion/ch17/expected/l_fixed.txt")

    SR, gam = c.sens_ratio()
    SRd = c.direct_sens(c.trap_ratio)
    r = Report()
    r.kv("trap thermal flux per fission, R", c.trap_ratio(sol), ".5f")
    r.line("(units: n/cm2/s per fission/cm2/s of slab face; phi of n v-bar type)")
    r.line("S_R = direct + indirect (GPT) vs re-solved (+-1 %):")
    r.table(["parameter", "direct", "indirect", "total", "re-solved"],
            [[l, a[1], a[2], a[0], d] for l, a, d in zip(c.LABELS, SR, SRd)],
            ["s", "+.4f", "+.4f", "+.4f", "+.4f"])
    h1, h2 = c.response_vectors(sol)
    s = model.ratio_source(sol["phi"], h1, h2)
    r.kv("check s . phi", float(s @ sol["phi"]), "+.1e")
    r.kv("check Gamma . (F phi)", float(gam @ (sol["F"] @ sol["phi"])), "+.1e")
    Ce = c.covariance_ext()
    SRe = c.sens_ratio_ext()
    Ske = c.sens_k_ext()
    rows, var = budget_rows(SRe, Ce, c.LABELS_EXT)
    r.line()
    r.line("uncertainty budget of R (relative, %); last row: the nu-bar")
    r.line("of the fission-rate weight (S = +1, same nu-bar error as nSf):")
    r.table(["parameter", "S", "u %", "S u %", "share"], rows,
            ["s", "+.4f", ".3f", "+.3f", "+.3f"])
    r.kv("u(R), full covariance (%)", 100 * math.sqrt(var), ".4f")
    r.kv("u(R), correlations ignored (%)",
         100 * math.sqrt(model.sandwich(SRe, np.diag(np.diag(Ce)))), ".4f")
    mat = ["fuel" if l.startswith("fuel") or l == c.NU_LABEL else "water"
           for l in c.LABELS_EXT]
    Cm = np.array([[Ce[a, b] if mat[a] == mat[b] else 0.0
                    for b in range(c.NP_EXT)] for a in range(c.NP_EXT)])
    r.kv("u(R), fuel-water correlations ignored (%)",
         100 * math.sqrt(model.sandwich(SRe, Cm)), ".4f")
    r.kv("u(R) if nu-bar were a fission-rate error (%)",
         100 * math.sqrt(model.sandwich(SR[:, 0], C)), ".4f")
    CR = model.sandwich_matrix(np.vstack([Ske, SRe]), Ce)
    r.kv("correlation of k and R", CR[0, 1] / math.sqrt(CR[0, 0] * CR[1, 1]), "+.4f")
    r.save("companion/ch17/expected/l_gpt.txt")
    write_csv("diagrams/data/ch17-sens.csv", ["i", "Sk", "SR"],
              [[i + 1, Sk[i], SR[i, 0]] for i in range(c.NP)])
    msh = sol["mesh"]
    n = msh.n
    x = msh.xc()
    gm = gam / np.max(np.abs(gam))
    ph = sol["phi"] / np.max(sol["phi"][n:])
    pa = sol["phia"] / np.max(sol["phia"][n:])
    write_csv("diagrams/data/ch17-gamma.csv",
              ["x", "phi1", "phi2", "ad1", "ad2", "g1", "g2"],
              [[x[i], ph[i], ph[n + i], pa[i], pa[n + i], gm[i], gm[n + i]]
               for i in range(n)])

    dsa = c.R("ch17.target")["dsa2_trap"]
    sol1 = c.solve(dsa2_trap=dsa)
    dr = worth(sol, sol1)
    der1 = c.operator_derivatives(dsa2_trap=dsa)
    Sk1 = c.sens_k(sol1, der1)
    Sw = np.array([model.worth_sens(Sk[i], sol["k"], Sk1[i], sol1["k"], dr)
                   for i in range(c.NP)])

    def w_of(f):
        return worth(c.solve(f, adjoint=False), c.solve(f, dsa, adjoint=False))

    Swd = []
    for j in range(c.NP):
        fp, fm = np.ones(c.NP), np.ones(c.NP)
        fp[j] += 0.01
        fm[j] -= 0.01
        Swd.append((w_of(fp) - w_of(fm)) / (0.02 * dr))
    r = Report()
    r.kv("target in the trap: added Sigma_a2 (1/cm)", dsa, ".4f")
    r.kv("k without / with target", f"{sol['k']:.6f}  {sol1['k']:.6f}")
    r.kv("worth 1/k0 - 1/k1 (pcm)", 1e5 * dr, ".2f")
    r.line("S of the worth: from the two S_k vectors vs re-solved (+-1 %):")
    r.table(["parameter", "S_k0", "S_k1", "S_worth", "re-solved"],
            [[l, a, b, w, d] for l, a, b, w, d in zip(c.LABELS, Sk, Sk1, Sw, Swd)],
            ["s", "+.4f", "+.4f", "+.4f", "+.4f"])
    vw = model.sandwich(Sw, C)
    r.kv("u(worth) relative (%)", 100 * math.sqrt(vw), ".3f")
    r.kv("u(worth) (pcm)", 1e5 * abs(dr) * math.sqrt(vw), ".3f")
    r.kv("u(k0) relative (%)", 100 * math.sqrt(model.sandwich(Sk, C)), ".3f")
    r.kv("u(k0) / |worth|", math.sqrt(model.sandwich(Sk, C)) / abs(dr), ".1f")
    r.save("companion/ch17/expected/l_worth.txt")


if __name__ == "__main__":
    main()
