"""Chapter 17 lesson g: representativity of two synthetic experiments
(A-326) for the two applications of the teaching slab (k and the trap
flux per fission R), and generalized least-squares adjustment.

E1: k of a critical slab without the trap (fuel from the centre).
E2: trap-to-fuel thermal flux ratio in the slab itself (foil ratio).

Outputs: expected/l_repr.txt, l_adjust.txt."""
from __future__ import annotations

import functools
import math

import numpy as np

import common as c
import model
from homayoun.report import Report


def e1_regions():
    s = c.slab_spec()
    return (1e-6, s["trap_half_cm"] + s["fuel_cm"], s["reflector_cm"])


def e1_solve(f=None, adjoint=True):
    """Slab without trap: a vanishing trap layer (one cell of 1e-6 cm)."""
    return c.solve(f, adjoint=adjoint, regions=e1_regions())


def e2_vectors(sol):
    """h1: trap thermal flux average; h3: fuel thermal flux average."""
    msh = sol["mesh"]
    n = msh.n
    V = msh.volumes()
    h1, _ = c.response_vectors(sol)
    fuel = c.region_mask(msh, "fuel")
    h3 = np.zeros(2 * n)
    h3[n:][fuel] = V[fuel] / V[fuel].sum()
    return h1, h3


def e2_value(sol):
    h1, h3 = e2_vectors(sol)
    return model.ratio_value(sol["phi"], h1, h3)


@functools.lru_cache(maxsize=None)
def sensitivities():
    """Rows: E1 (k of the trap-less slab), E2 (trap/fuel thermal flux),
    A1 (k), A2 (R)."""
    Sk = c.sens_k()
    SR = c.sens_ratio()[0][:, 0]
    sol = c.base()
    h1, h3 = e2_vectors(sol)
    gam, _ = model.gpt_adjoint(sol, model.ratio_source(sol["phi"], h1, h3))
    der = c.derivs()
    SE2 = np.array([model.ratio_sens(sol, gam, h1, h3, d["dA"], d["dF"])[0]
                    for d in der])
    s1 = e1_solve()
    der1 = []
    for j in range(c.NP):
        fp, fm = np.ones(c.NP), np.ones(c.NP)
        fp[j] += 1e-4
        fm[j] -= 1e-4
        Ap, Fp = c.m11.operators(c.mesh(fp, regions=e1_regions()))
        Am, Fm = c.m11.operators(c.mesh(fm, regions=e1_regions()))
        der1.append(((Ap - Am) / 2e-4, (Fp - Fm) / 2e-4))
    SE1 = np.array([model.k_sens(s1, a, b) for a, b in der1])
    # thirteen inputs: the twelve parameters and the fission-rate nu-bar,
    # to which only A2 = R (a flux per fission) responds (S = +1)
    return ({"E1": c.ext(SE1), "E2": c.ext(SE2), "A1": c.ext(Sk),
             "A2": c.ext(SR, 1.0)}, s1, e2_value(sol))


def main():
    C = c.covariance_ext()
    S, s1, e2 = sensitivities()
    ex = c.R("ch17.experiments")
    r = Report()
    r.kv("E1: k of the slab without trap", s1["k"], ".5f")
    r.kv("E2: trap / fuel thermal flux", e2, ".4f")
    r.line("relative sensitivities:")
    r.table(["parameter", "E1", "E2", "A1 = k", "A2 = R"],
            [[c.LABELS_EXT[q], S["E1"][q], S["E2"][q], S["A1"][q], S["A2"][q]]
             for q in range(c.NP_EXT)], ["s", "+.4f", "+.4f", "+.4f", "+.4f"])
    names = ["E1", "E2", "A1", "A2"]
    M = model.sandwich_matrix(np.vstack([S[n] for n in names]), C)
    sd, Rm = model.corr_from_cov(M)
    r.line()
    r.kv("data-induced u (%) E1 E2 A1 A2",
         "  ".join(f"{100 * x:.3f}" for x in sd))
    r.line("representativity r (correlation of data-induced errors):")
    r.table(["", "E1", "E2", "A1", "A2"],
            [[names[a]] + [Rm[a, b] for b in range(4)] for a in range(4)],
            ["s", "+.4f", "+.4f", "+.4f", "+.4f"])
    r.line()
    r.line("posterior u of an application after one experiment")
    r.line("(Eq. post-one; teaching measurement u):")
    rows = []
    for a in ("A1", "A2"):
        ia = names.index(a)
        row = [a, 100 * sd[ia]]
        for e, ue in (("E1", ex["E1_unc"]), ("E2", ex["E2_unc"])):
            ie = names.index(e)
            v = model.posterior_var_one(M[ia, ia], M[ie, ie], M[ia, ie], ue ** 2)
            row.append(100 * math.sqrt(v))
            row.append(100 * sd[ia] * math.sqrt(1 - Rm[ia, ie] ** 2))
        rows.append(row)
    r.table(["appl.", "prior %", "E1 %", "E1 ideal %", "E2 %", "E2 ideal %"],
            rows, ["s", ".3f", ".3f", ".3f", ".3f", ".3f"])
    r.save("companion/ch17/expected/l_repr.txt")

    # scalar adjustment: one parameter (fuel S12) and experiment E2
    q = c.LABELS.index("fuel S12")
    up = math.sqrt(C[q, q])
    Sq = S["E2"][q]
    v = ex["E2_unc"] ** 2
    d = ex["E2_dev"]
    gain = up ** 2 * Sq / (Sq ** 2 * up ** 2 + v)
    r = Report()
    r.line("scalar adjustment: parameter fuel S12, experiment E2")
    r.kv("prior u_p (%)", 100 * up, ".4f")
    r.kv("S of E2 to it", Sq, "+.4f")
    r.kv("measurement u, deviation d (%)", f"{100 * ex['E2_unc']:.2f}  {100 * d:+.2f}")
    r.kv("gain G = u_p^2 S / (S^2 u_p^2 + v)", gain, "+.5f")
    r.kv("adjusted change of fuel S12 (%)", 100 * gain * d, "+.4f")
    r.kv("posterior u_p (%)",
         100 * up * math.sqrt(v / (Sq ** 2 * up ** 2 + v)), ".4f")
    r.line()
    Smat = np.vstack([S["E1"], S["E2"]])
    V = np.diag([ex["E1_unc"] ** 2, ex["E2_unc"] ** 2])
    dv = np.array([ex["E1_dev"], ex["E2_dev"]])
    xp, Cp, chi2, K = model.gls_update(np.zeros(c.NP_EXT), C, Smat, V, dv)
    r.line("GLS with E1 and E2 (all thirteen inputs, Eq. gls):")
    sd0 = np.sqrt(np.diag(C))
    sd1 = np.sqrt(np.diag(Cp))
    r.table(["parameter", "change %", "prior u %", "post u %"],
            [[c.LABELS_EXT[q], 100 * xp[q], 100 * sd0[q], 100 * sd1[q]]
             for q in range(c.NP_EXT)], ["s", "+.4f", ".3f", ".3f"])
    r.kv("chi^2 of the prior (2 experiments)", chi2, ".3f")
    W = Smat @ C @ Smat.T + V
    r.kv("u of the predicted E1, E2 (%)",
         f"{100 * math.sqrt(W[0, 0]):.3f}  {100 * math.sqrt(W[1, 1]):.3f}")
    r.kv("E after adjustment: (E - C')/C' (%)",
         "  ".join(f"{100 * (dv[i] - Smat[i] @ xp):+.4f}" for i in range(2)))
    rows = []
    for a in ("A1", "A2"):
        rows.append([a, 100 * float(S[a] @ xp),
                     100 * math.sqrt(model.sandwich(S[a], C)),
                     100 * math.sqrt(model.sandwich(S[a], Cp))])
    r.table(["appl.", "predicted change %", "prior u %", "post u %"], rows,
            ["s", "+.4f", ".3f", ".3f"])
    r.save("companion/ch17/expected/l_adjust.txt")


if __name__ == "__main__":
    main()
