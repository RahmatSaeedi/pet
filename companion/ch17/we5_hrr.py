"""WE 17-5 (N): sensitivities of k and of the trap thermal flux per
fission in Chapter 11's 2-D two-group HRR teaching model, by one
forward, one adjoint and one generalized-adjoint solution; three of them
checked by re-solving; the sandwich with the covariance
(graphite constants independent, 5 %).

Output: expected/we5_hrr.txt."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model
from homayoun.chapters import load
from homayoun.report import Report

c11 = load(11, "common")
m11 = load(11, "model")
ls11 = load(11, "l_sensitivity")
STEP = 1e-4
MAP = {"fuel Sa1": "fuel Sa1", "fuel Sa2": "fuel Sa2", "fuel nuSf1": "fuel nSf1",
       "fuel nuSf2": "fuel nSf2", "fuel S12": "fuel S12", "fuel D1": "fuel D1",
       "fuel D2": "fuel D2", "water Sa2": "water Sa2", "water S12": "water S12",
       "water D2": "water D2", c.NU_LABEL: c.NU_LABEL}


def label(mat, attr, g):
    name = {"sa": "Sa", "nsf": "nuSf", "s": "S12", "D": "D"}[attr]
    return f"{mat} {name}" + ("" if attr == "s" else str(g + 1))


def mesh_scaled(mesh, mat, attr, g, f):
    mats = [ls11.scaled(m, attr, g, f) if ls11.owner(m) == mat else m
            for m in mesh.mats]
    return mesh.with_mats(mats=mats)


def vectors(sol):
    """h1: trap-cell thermal flux average; h2: fission rate (sf V)."""
    msh = sol["mesh"]
    n = msh.n
    V = msh.volumes()
    trap = msh.imat.ravel() == msh.tags["index"]["trap"]
    h1 = np.zeros(2 * n)
    h1[n:][trap] = V[trap] / V[trap].sum()
    h2 = np.zeros(2 * n)
    im = msh.imat.ravel()
    for g in range(2):
        h2[g * n:(g + 1) * n] = np.array([msh.mats[i].sf[g] for i in im]) * V
    return h1, h2


def covariance(labels):
    """Labels of the 2-D model's constants (and the fission-rate nu-bar)."""
    C12 = c.covariance_ext()
    u_g = c.R("ch17.teaching_unc")["graphite"]
    n = len(labels)
    C = np.zeros((n, n))
    for a, la in enumerate(labels):
        for b, lb in enumerate(labels):
            if la in MAP and lb in MAP:
                C[a, b] = C12[c.LABELS_EXT.index(MAP[la]),
                              c.LABELS_EXT.index(MAP[lb])]
            elif la == lb:
                C[a, b] = u_g ** 2
    return C


# [start: solve]
def solve():
    sol = c11.hrr_solution()
    msh = sol["mesh"]
    h1, h2 = vectors(sol)
    s = model.ratio_source(sol["phi"], h1, h2)
    gam, _ = model.gpt_adjoint(sol, s)
    rows = []
    for mat, attr, g in ls11.CASES:
        Ap, Fp = m11.operators(mesh_scaled(msh, mat, attr, g, 1 + STEP))
        Am, Fm = m11.operators(mesh_scaled(msh, mat, attr, g, 1 - STEP))
        dA, dF = (Ap - Am) / (2 * STEP), (Fp - Fm) / (2 * STEP)
        sk = model.k_sens(sol, dA, dF)
        _, h2p = vectors({"mesh": mesh_scaled(msh, mat, attr, g, 1 + STEP)})
        _, h2m = vectors({"mesh": mesh_scaled(msh, mat, attr, g, 1 - STEP)})
        dh2 = (h2p - h2m) / (2 * STEP)
        sr = model.ratio_sens(sol, gam, h1, h2, dA, dF, None, dh2)
        rows.append([label(mat, attr, g), sk, sr[0], sr[1]])
    checks = []
    for mat, attr, g in (ls11.CASES[1], ls11.CASES[4], ls11.CASES[9]):
        out = []
        for f in (1.01, 0.99):
            msh_f = mesh_scaled(msh, mat, attr, g, f)
            sp = m11.solve(msh_f, adjoint_too=False)
            out.append((sp["k"], model.ratio_value(sp["phi"], *vectors(sp))))
        R0 = model.ratio_value(sol["phi"], h1, h2)
        checks.append([label(mat, attr, g),
                       (out[0][0] - out[1][0]) / (0.02 * sol["k"]),
                       (out[0][1] - out[1][1]) / (0.02 * R0)])
    return sol, rows, checks
# [end: solve]


def main():
    sol, rows, checks = solve()
    labels = [x[0] for x in rows] + [c.NU_LABEL]
    C = covariance(labels)
    Sk = c.ext([x[1] for x in rows], 0.0)
    SR = c.ext([x[2] for x in rows], 1.0)
    r = Report()
    r.kv("2-D model k (Ch 11)", sol["k"], ".5f")
    r.line("S_k and S_R (R = trap thermal flux per fission), adjoint/GPT:")
    r.table(["constant", "S_k", "S_R", "S_R direct"], rows,
            ["s", "+.4f", "+.4f", "+.4f"])
    r.line("re-solved check (+-1 %):")
    r.table(["constant", "S_k", "S_R"], checks, ["s", "+.4f", "+.4f"])
    CR = model.sandwich_matrix(np.vstack([Sk, SR]), C)
    r.kv("u(k) (%)", 100 * math.sqrt(CR[0, 0]), ".3f")
    r.kv("u(R) (%)", 100 * math.sqrt(CR[1, 1]), ".3f")
    r.kv("correlation of k and R", CR[0, 1] / math.sqrt(CR[0, 0] * CR[1, 1]), "+.4f")
    r.kv("u(R) without correlations (%)",
         100 * math.sqrt(model.sandwich(SR, np.diag(np.diag(C)))), ".3f")
    r.kv("u(R) if nu-bar were a fission-rate error (%)",
         100 * math.sqrt(model.sandwich(SR[:-1], C[:-1, :-1])), ".3f")
    r.save("companion/ch17/expected/we5_hrr.txt")


if __name__ == "__main__":
    main()
