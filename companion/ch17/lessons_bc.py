"""Chapter 17 lessons b and c: the uncertainty budget of k_inf, finite-
difference sensitivities, the covariance of two group constants, the
sandwich rule and the eigen-decomposition of a covariance matrix.

Outputs: expected/l_budget.txt, l_fd.txt, l_cov.txt, l_sandwich.txt,
l_eigen.txt; plot data diagrams/data/ch17-ellipse.csv, ch17-fd.csv."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model
from homayoun import data
from homayoun.report import Report, write_csv


def kinf(p):
    """Two-group k_inf (Ch 11 eq-ch11-kinf2) from (nsf1, nsf2, sa1, sa2, s12)."""
    nsf1, nsf2, sa1, sa2, s12 = p
    return (nsf1 + nsf2 * s12 / sa2) / (sa1 + s12)


def fuel_p():
    f = c.base_constants()["fuel"]
    return [f["nsf"][0], f["nsf"][1], f["sa"][0], f["sa"][1], f["s12"][0]]


def analytic_S(p):
    """Relative sensitivities of k_inf to its five constants, closed form."""
    nsf1, nsf2, sa1, sa2, s12 = p
    num = nsf1 + nsf2 * s12 / sa2
    a, b = nsf1 / num, nsf2 * s12 / sa2 / num
    den = sa1 + s12
    return {"nSf1": a, "nSf2": b, "Sa1": -sa1 / den, "Sa2": -b,
            "S12": b - s12 / den}


def pair_cov():
    """2 x 2 relative covariance of (fuel nSf2, fuel Sa2) from the
    components of A-321 (only Appendix C data enter these two)."""
    C = c.covariance()
    i, j = c.LABELS.index("fuel nSf2"), c.LABELS.index("fuel Sa2")
    return C[np.ix_([i, j], [i, j])]


# [start: budget]
def budget():
    p = fuel_p()
    S = analytic_S(p)
    C2 = pair_cov()
    u_nsf, u_sa = math.sqrt(C2[0, 0]), math.sqrt(C2[1, 1])
    terms = [S["nSf2"] * u_nsf, S["Sa2"] * u_sa]
    indep = math.sqrt(sum(t * t for t in terms))
    return p, S, (u_nsf, u_sa), terms, indep
# [end: budget]


def fd_study():
    p = fuel_p()
    S = analytic_S(p)["Sa2"]

    def f(x):
        q = list(p)
        q[3] = x
        return kinf(q)

    x0 = p[3]
    rows = []
    for e in range(1, 13):
        eps = 10.0 ** (-e)
        fw = model.fd_forward(f, x0, eps * x0) * x0 / f(x0)
        ce = model.fd_central(f, x0, eps * x0) * x0 / f(x0)
        rows.append([eps, fw, abs(fw - S), ce, abs(ce - S)])
    return S, rows


def lu_sens():
    lu = c.R("ch17.lu177")
    phi = c.trap_mean_flux()
    fr = c.R("spectra06.f_ratio")[0]
    n = data.nuclear()["neutron_xs"]["nuclides"]["Lu-176"]
    g = lu_g()
    r = model.lu_rate(phi, g, n["sigma_g"]["value"], n["I_g"]["value"], fr)
    lam = math.log(2) / data.half_life("Lu-177", "s")
    t = lu["t_irr_d"] * 86400.0
    exact = model.lu177_dlnA_dlnr(r, lam, t)
    fd = model.rel_sens_fd(lambda x: model.lu177_per_atom(x, lam, t), r, 0.01)
    return r, lam, t, exact, fd


def lu_g() -> float:
    """Westcott g of Lu-176 at 38 C, read by name from Chapter 6
    (companion/ch06/expected/we3_hogdahl.txt, WE 6-3)."""
    import os
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    f = os.path.join(root, "ch06", "expected", "we3_hogdahl.txt")
    for line in open(f, encoding="utf-8"):
        if line.startswith("Lu-176 g(T) from resonance parameters"):
            return float(line.split()[-1])
    raise ValueError("Lu-176 g not found in Ch 6 output")


def main():
    p, S, u, terms, indep = budget()
    r = Report()
    r.line("Fuel cell (EIR, 9.94 % burnup row): two-group k_inf")
    r.kv("nu Sigma_f2, Sigma_a2 (1/cm)", f"{p[1]:.4e}  {p[3]:.4e}")
    r.kv("k_inf", kinf(p), ".5f")
    r.line("relative sensitivities (closed form, eq-ch11-kinf2):")
    r.table(["constant", "S"], [[k, v] for k, v in S.items()], ["s", "+.4f"])
    r.line()
    r.line("budget with two inputs, independent (rel. 1 sd, %):")
    r.table(["input", "u (%)", "S", "S u (%)"],
            [["nu Sigma_f2", 100 * u[0], S["nSf2"], 100 * terms[0]],
             ["Sigma_a2", 100 * u[1], S["Sa2"], 100 * terms[1]]],
            ["s", ".3f", "+.4f", "+.3f"])
    r.kv("u(k_inf), independent", 100 * indep, ".3f", "%")
    r.save("companion/ch17/expected/l_budget.txt")

    S_a2, rows = fd_study()
    rl, lam, t, ex, fd = lu_sens()
    r = Report()
    r.kv("S(k_inf; Sigma_a2), closed form", S_a2, "+.10f")
    r.line("finite differences with relative step eps:")
    r.table(["eps", "forward", "|error|", "central", "|error|"],
            rows, [".0e", "+.10f", ".1e", "+.10f", ".1e"])
    r.line()
    r.line("Lu-177 activity at EOB vs capture rate omega (with burn-up):")
    r.kv("omega per Lu-176 atom (1/s)", rl, ".4e")
    r.kv("lambda Lu-177 (1/s)", lam, ".4e")
    r.kv("omega t, lambda t", f"{rl * t:.4f}  {lam * t:.4f}")
    r.kv("S(A; omega) closed form", ex, ".4f")
    r.kv("S(A; omega) central, 1 %", fd, ".4f")
    n0, n1 = model.lu177_per_atom(rl, lam, t), model.lu177_per_atom(1.01 * rl, lam, t)
    r.kv("Lu-177 per atom at omega, 1.01 omega", f"{n0:.6f}  {n1:.6f}")
    r.kv("S(A; omega) forward, 1 %", (n1 / n0 - 1) / 0.01, ".3f")
    # the activity is lambda N: both factors move with the decay constant
    r.kv("S(A; lambda) central, 1 %", model.rel_sens_fd(
        lambda y: y * model.lu177_per_atom(rl, y, t), lam, 0.01), ".3f")
    r.save("companion/ch17/expected/l_fd.txt")
    write_csv("diagrams/data/ch17-fd.csv", ["eps", "fw", "ce"],
              [[x[0], max(x[2], 1e-16), max(x[4], 1e-16)] for x in rows])

    C2 = pair_cov()
    sd, Rm = model.corr_from_cov(C2)
    r = Report()
    r.line("relative covariance of (nu Sigma_f2, Sigma_a2) of the fuel")
    r.line("(from the Appendix C uncertainties, lesson d; units: 1e-6)")
    r.table(["", "nu Sigma_f2", "Sigma_a2"],
            [["nu Sigma_f2", 1e6 * C2[0, 0], 1e6 * C2[0, 1]],
             ["Sigma_a2", 1e6 * C2[1, 0], 1e6 * C2[1, 1]]],
            ["s", ".3f", ".3f"])
    r.kv("standard deviations (%)", f"{100 * sd[0]:.3f}  {100 * sd[1]:.3f}")
    r.kv("correlation coefficient r", Rm[0, 1], ".4f")
    r.kv("determinant (1e-12)", 1e12 * np.linalg.det(C2), ".4f")
    f = c.base_constants()["fuel"]
    a = np.diag([f["nsf"][1], f["sa"][1]])
    Cabs = a @ C2 @ a
    r.kv("absolute cov (1/cm^2), 1,2", Cabs[0, 1], ".4e")
    r.kv("absolute sd nu Sigma_f2 (1/cm)", math.sqrt(Cabs[0, 0]), ".4e")
    r.kv("absolute sd Sigma_a2 (1/cm)", math.sqrt(Cabs[1, 1]), ".4e")
    r.save("companion/ch17/expected/l_cov.txt")

    Sv = np.array([S["nSf2"], S["Sa2"]])
    r = Report()
    r.line("sandwich rule for k_inf with the two inputs, r varied:")
    rows = []
    for rr in (-1.0, 0.0, Rm[0, 1], 0.5, 1.0):
        Ct = model.cov_from_sd_corr(sd, [[1, rr], [rr, 1]])
        rows.append([f"{rr:+.4f}", 100 * math.sqrt(model.sandwich(Sv, Ct))])
    r.table(["r", "u(k_inf) (%)"], rows, ["s", ".4f"])
    t3 = model.contributions(Sv, C2)
    r.line("terms S_i C_ij S_j with the evaluated r (1e-6):")
    r.table(["", "nu Sigma_f2", "Sigma_a2"],
            [["nu Sigma_f2", 1e6 * t3[0, 0], 1e6 * t3[0, 1]],
             ["Sigma_a2", 1e6 * t3[1, 0], 1e6 * t3[1, 1]]],
            ["s", "+.3f", "+.3f"])
    r.kv("sum (1e-6)", 1e6 * t3.sum(), ".3f")
    # two responses: k_inf and the thermal diffusion area L2^2 = D2/Sa2
    i_d2 = c.LABELS.index("fuel D2")
    i_n, i_a = c.LABELS.index("fuel nSf2"), c.LABELS.index("fuel Sa2")
    idx = [i_n, i_a, i_d2]
    C3 = c.covariance()[np.ix_(idx, idx)]
    Smat = np.array([[S["nSf2"], S["Sa2"], 0.0], [0.0, -1.0, 1.0]])
    CR = model.sandwich_matrix(Smat, C3)
    sdR, RR = model.corr_from_cov(CR)
    r.line()
    r.line("two responses (k_inf, L2^2 = D2/Sigma_a2), inputs")
    r.line("(nu Sigma_f2, Sigma_a2, D2): C_R = S C S^T")
    r.kv("u(k_inf), u(L2^2) (%)", f"{100 * sdR[0]:.4f}  {100 * sdR[1]:.4f}")
    r.kv("correlation of the two responses", RR[0, 1], "+.4f")
    r.save("companion/ch17/expected/l_sandwich.txt")

    l1, l2, th = model.eig_2x2_sym(C2[0, 0], C2[0, 1], C2[1, 1])
    w, Q = model.eig_sym(C2)
    r = Report()
    r.line("eigen-decomposition of the 2 x 2 covariance (1e-6):")
    r.kv("closed form lambda1, lambda2", f"{1e6 * l1:.4f}  {1e6 * l2:.4f}")
    r.kv("numpy eigh lambda1, lambda2", f"{1e6 * w[0]:.4f}  {1e6 * w[1]:.4f}")
    r.kv("angle of q1 (degrees)", math.degrees(th), ".2f")
    r.kv("q1", f"({Q[0, 0]:+.4f}, {Q[1, 0]:+.4f})")
    r.kv("q2", f"({Q[0, 1]:+.4f}, {Q[1, 1]:+.4f})")
    r.kv("q1 . q2", float(Q[:, 0] @ Q[:, 1]), "+.1e")
    r.kv("sd along q1, q2 (%)",
         f"{100 * math.sqrt(w[0]):.4f}  {100 * math.sqrt(w[1]):.4f}")
    proj = Q.T @ Sv
    r.kv("S . q1, S . q2", f"{proj[0]:+.4f}  {proj[1]:+.4f}")
    r.kv("var via eigen terms (1e-6)",
         f"{1e6 * w[0] * proj[0] ** 2:.4f} + {1e6 * w[1] * proj[1] ** 2:.4f}")
    r.kv("sum = sandwich (1e-6)", 1e6 * model.sandwich(Sv, C2), ".4f")
    # the physical sources: the independent components (columns of J)
    comps = c.components()
    J = c.jacobian(comps)
    ii = [c.LABELS.index("fuel nSf2"), c.LABELS.index("fuel Sa2")]
    Sc = Sv @ J[ii, :]
    var_c = [(comps[q]["name"], (Sc[q] * comps[q]["u"]) ** 2)
             for q in range(len(comps)) if abs(Sc[q]) > 0]
    tot_c = sum(v for _, v in var_c)
    r.line("the same variance by independent component (1e-6, share):")
    r.table(["component", "var", "share"],
            [[n_, 1e6 * v, v / tot_c] for n_, v in var_c], ["s", ".4f", ".3f"])
    r.line()
    bad = np.array([[1.0, 0.9, 0.9], [0.9, 1.0, -0.9], [0.9, -0.9, 1.0]])
    wb = np.linalg.eigvalsh(bad)
    r.line("a 'correlation matrix' with r12 = r13 = 0.9, r23 = -0.9:")
    r.kv("eigenvalues", "  ".join(f"{x:+.4f}" for x in sorted(wb)[::-1]))
    a = np.array([1.0, -1.0, -1.0])
    r.kv("a^T R a for a = (1, -1, -1)", float(a @ bad @ a), "+.4f")
    r.save("companion/ch17/expected/l_eigen.txt")
    pts = []
    for k in range(73):
        ang = 2 * math.pi * k / 72
        z = np.array([math.cos(ang), math.sin(ang)])
        x = Q @ (np.sqrt(w) * z)
        pts.append([100 * x[0], 100 * x[1], 200 * x[0], 200 * x[1]])
    write_csv("diagrams/data/ch17-ellipse.csv", ["x1", "y1", "x2", "y2"], pts)
    write_csv("diagrams/data/ch17-axes.csv", ["x", "y", "xb", "yb"],
              [[100 * math.sqrt(w[0]) * Q[0, 0], 100 * math.sqrt(w[0]) * Q[1, 0],
                100 * math.sqrt(w[1]) * Q[0, 1], 100 * math.sqrt(w[1]) * Q[1, 1]]])


if __name__ == "__main__":
    main()
