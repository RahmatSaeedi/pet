"""Second looks at the chapter's own numbers (round two of Chapter 16).

Parts (argument = one name, default all):
  budget       the errors of ONE calculation: the diffusion row with 0.5 and
               0.25 cm cells (mesh error and diffusion error, both signed)
  correlation  long runs of the core row: correlation of successive
               generations for k and for the thermal flux in the flux trap
  row          the transport equation of the core row without random numbers
  series       all 252 low-enriched thermal experiments of Table LIX of the
               ENDF/B-VIII.1 paper: rods, solutions, series, and the
               prediction interval of the sixteen chosen ones
  bound        continuous-energy Monte Carlo of the cell with hydrogen bound
               in water and with free hydrogen
  collapse     the same Monte Carlo collapsed to three groups, its constants
               given to the method of characteristics
  unresolved   how many neutrons of the cell uranium absorbs where its
               resonances are not resolved
Outputs companion/ch16/expected/l_<part>.txt.
"""
from __future__ import annotations

import csv
import math
import os
import re
import sys

import numpy as np
from scipy import stats

import l_workers
from common import cell_geom, cell_library, core_regions, core_spec, load, model, reg
from homayoun.report import ROOT, Report

E5 = 1.0e5
FOLDER = os.path.join(ROOT, "research", "ch09-montecarlo")


def published(name, pattern):
    """A number from another output file of this chapter."""
    path = os.path.join(ROOT, "companion", "ch16", "expected", name)
    return [float(v) for v in re.search(pattern, open(path, encoding="utf-8").read()).groups()]


# ----------------------------------------------------------------- budget
def out_budget():
    import p_nodal
    k_mc, s_mc = published("we5_trap.txt", r"k \(collision estimator\) \.+ ([\d.]+) \+- ([\d.]+)")
    k_ex = p_nodal.nodal_k()
    r = Report()
    r.line("One calculation, one budget: diffusion of the core row")
    r.kv("exact k of the diffusion equation (nodal)", k_ex, ".6f")
    r.kv("k of the transport equation (Monte Carlo)", f"{k_mc:.5f} +- {s_mc:.5f}")
    r.kv("its relative standard error", s_mc / k_mc * E5, ".0f", "x 1e-5")
    r.line("relative errors, in units of 1e-5, on the Monte Carlo value:")
    rows = []
    for h in (0.5, 0.25):
        k = p_nodal.fd(h).k
        rows.append([h, k, (k - k_ex) / k_mc * E5, (k_ex - k_mc) / k_mc * E5, (k - k_mc) / k_mc * E5])
    r.table(["h cm", "k FD", "mesh", "diffusion", "together"], rows,
            [".2f", ".6f", "+.0f", "+.0f", "+.0f"])
    r.kv("halving the cells changes the sum by", (rows[1][4] / rows[0][4] - 1) * 100, "+.1f", "%")
    r.save("companion/ch16/expected/l_budget.txt")


# ------------------------------------------------------------ correlation
def autocorr(chains, lag):
    """Correlation of generation i with generation i + lag, over all chains,
    about the common mean."""
    m = np.mean(np.concatenate(chains))
    num = sum(float(np.sum((c[:-lag] - m) * (c[lag:] - m))) for c in chains)
    den = sum(len(c) - lag for c in chains)
    var = float(np.mean(np.concatenate([(c - m) ** 2 for c in chains])))
    return num / den / var


def out_correlation():
    n, inactive, active, chains, seed = reg("ch16.mc_generations")
    out = l_workers.run_all(l_workers.row_chain, [(n, inactive, active, seed + i)
                                                  for i in range(chains)])
    ks, fs = [o[0] for o in out], [o[1] for o in out]
    m10 = load(10, "model")
    sol = m10.fd_solve([(m, w) for m, w in core_regions()], h=0.1, bz2=core_spec()["bperp2"],
                       tol=1e-12)
    d = np.diff(sol.k_history)
    dr = float(np.median(d[4:12] / d[3:11]))
    total = chains * active
    r = Report()
    r.line("Correlation of successive generations, analog run of the core row")
    r.kv("chains x active generations x histories", f"{chains} x {active} x {n}")
    k, sk = model.batch_mean(np.concatenate(ks))
    f, sf = model.batch_mean(np.concatenate(fs))
    r.kv("k", f"{k:.5f} +- {sk:.5f}")
    r.kv("thermal flux in the flux trap", f"{f:.5f} +- {sf:.5f}")
    r.kv("standard error of a correlation", 1 / math.sqrt(total), ".3f")
    r.kv("dominance ratio of the row (diffusion)", dr, ".3f")
    lags = range(1, 9)
    rk = [autocorr(ks, j) for j in lags]
    rf = [autocorr(fs, j) for j in lags]
    r.table(["lag", "k", "trap flux", "r^j", "r d^(j-1)"],
            [[j, a, b, rf[0] ** j, rf[0] * dr ** (j - 1)] for j, a, b in zip(lags, rk, rf)],
            ["d", "+.3f", "+.3f", ".3f", ".3f"])
    r1 = rf[0]
    r.line("true standard error / the one from independent generations:")
    r.kv("  if the correlation falls as r^j", math.sqrt((1 + r1) / (1 - r1)), ".2f")
    r.kv("  if it falls with the dominance ratio", math.sqrt(1 + 2 * r1 / (1 - dr)), ".2f")
    r.kv("  sqrt(1 + 2 x sum of the measured lags 1-5), trap flux, k",
         f"{math.sqrt(1 + 2 * sum(rf[:5])):.2f}, {math.sqrt(1 + 2 * sum(rk[:5])):.2f}")
    for name, c, rr in (("trap flux", fs, rf), ("k", ks, rk)):
        size = 25
        g = np.concatenate(c)
        b = np.concatenate([v.reshape(-1, size).mean(axis=1) for v in c])
        fac = model.batch_mean(b)[1] / model.batch_mean(g)[1]
        r.kv(f"  from batches of {size} generations, {name}",
             f"{fac:.2f} +- {fac / math.sqrt(2 * len(b)):.2f}")
    r.save("companion/ch16/expected/l_correlation.txt")


# -------------------------------------------------------------------- row
def transport_k(geom, n_mu):
    """Slab transport without iteration on the scattering source: for every
    group the cell fluxes of unit sources are swept once (step
    characteristic, double-Gauss directions) and the balance is solved as a
    matrix equation. Left face reflecting, right face vacuum, fission
    neutrons born in group 1, no upscatter."""
    mu, wq = model.gauss_half(n_mu)
    h, N = geom.widths(), geom.n
    mats = [geom.mats[i] for i in geom.cell_mat]
    T = []
    for g in range(geom.G):
        st = np.array([m.sig_t[g] for m in mats])
        phi = np.zeros((N, N))
        psi = np.zeros((n_mu, N))                  # one column per unit source
        order = [(c, -1) for c in range(N - 1, -1, -1)] + [(c, 1) for c in range(N)]
        for c, _ in order:                         # inwards, mirror, outwards
            tau = (st[c] * h[c] / mu)[:, None]
            q = np.zeros((1, N))
            q[0, c] = 0.5 / st[c]
            psi, avg = model.segment(psi, q, tau)
            phi[c] += wq @ avg
        T.append(phi)
    I = np.eye(N)
    ss = lambda a, b: np.array([m.scat[a, b] for m in mats])
    G1 = np.linalg.solve(I - T[0] * ss(0, 0), T[0])
    G2 = np.linalg.solve(I - T[1] * ss(1, 1), T[1])
    f1, f2 = (np.array([m.nu_sig_f[g] for m in mats]) for g in (0, 1))
    src = f1.copy() + 1e-9
    k = 1.0
    for _ in range(400):
        p1 = G1 @ src
        p2 = G2 @ (ss(0, 1) * p1)
        new = f1 * p1 + f2 * p2
        k1 = float(np.sum(new * h) / np.sum(src * h))
        done = abs(k1 - k) < 1e-11
        src, k = new / k1, k1
        if done:
            break
    return k, p2


def out_row():
    from common import two_group_mg
    s = core_spec()
    mats = [two_group_mg(m, s["bperp2"]) for m, _ in core_regions()]
    w = [s["trap_half"], s["fuel"], s["refl"]]
    r = Report()
    r.line("The core row by the method of characteristics: transport, no chance")
    r.line("(same constants as the Monte Carlo run of WE 16-5)")
    rows = []
    for h, n_mu in ((0.2025, 8), (0.10125, 8), (0.10125, 16), (0.050625, 16)):
        nc = [int(round(x / h)) for x in w]
        g = model.slab_geom([(m, x, n) for m, x, n in zip(mats, w, nc)], "reflect", "vacuum")
        k, p2 = transport_k(g, n_mu)
        rows.append([h, n_mu, k, p2[:nc[0]].mean() / p2[nc[0]:nc[0] + nc[1]].mean()])
    r.table(["h cm", "directions", "k", "trap/fuel"], rows, [".4f", "d", ".5f", ".4f"])
    (_, _, ka, ra), (_, _, kb, rb) = rows[2:]
    k0, t0 = kb + (kb - ka) / 3, rb + (rb - ra) / 3       # error with h^2
    r.kv("limit h = 0 from the last two: k, trap/fuel", f"{k0:.4f}, {t0:.3f}")
    k_mc, s_mc = published("we5_trap.txt", r"k \(collision estimator\) \.+ ([\d.]+) \+- ([\d.]+)")
    t_mc, st_mc = published("we5_trap.txt", r"trap / fuel +([\d.]+) +([\d.e+-]+)")
    r.kv("Monte Carlo k", f"{k_mc:.5f} +- {s_mc:.5f}")
    r.kv("  difference / standard error", (k_mc - k0) / s_mc, "+.1f")
    r.kv("Monte Carlo trap/fuel", f"{t_mc:.3f} +- {st_mc:.3f}")
    r.kv("  difference / standard error", (t_mc - t0) / st_mc, "+.1f")
    r.save("companion/ch16/expected/l_row.txt")


# ----------------------------------------------------------------- series
def table_rows():
    path = os.path.join(ROOT, "data", "register.d", reg("bench16.ce_table_leu")["file"])
    with open(path, encoding="utf-8") as fh:
        return list(csv.DictReader(line for line in fh if not line.startswith("#")))


def two_means(a, b):
    """Difference of two means, its standard error, t, degrees of freedom and
    two-sided probability of the common-variance test, and the probability of
    the test that does not assume a common variance."""
    a, b = np.asarray(a), np.asarray(b)
    na, nb = len(a), len(b)
    s2 = ((na - 1) * a.var(ddof=1) + (nb - 1) * b.var(ddof=1)) / (na + nb - 2)
    se = math.sqrt(s2 * (1 / na + 1 / nb))
    t = (b.mean() - a.mean()) / se
    unequal = float(stats.ttest_ind(b, a, equal_var=False).pvalue)
    return b.mean() - a.mean(), se, t, na + nb - 2, 2 * stats.t.sf(abs(t), na + nb - 2), unequal


def out_series():
    rows = table_rows()
    name = [x["case"] for x in rows]
    ce = np.array([float(x["C81"]) / float(x["E"]) for x in rows])
    ce80 = np.array([float(x["C80"]) / float(x["E"]) for x in rows])
    rod = np.array([n.startswith("LCT") for n in name])
    series = {}
    for n, v in zip(name, ce):
        series.setdefault(n[:7], []).append(v)
    sm = {s: float(np.mean(v)) for s, v in series.items()}
    rs = [v for s, v in sm.items() if s.startswith("LCT")]
    ls = [v for s, v in sm.items() if s.startswith("LST")]
    pick = reg("bench16.icsbep_names")
    i16 = [name.index(n) for n in pick]
    c16 = ce[i16]
    r = Report()
    r.line("C/E with ENDF/B-VIII.1, all low-enriched thermal experiments of")
    r.line("Table LIX (arXiv:2511.03564v2, pp. 210-214)")
    r.kv("experiments: all, rods, solutions", f"{len(ce)}, {rod.sum()}, {(~rod).sum()}")
    r.kv("series: rods, solutions", f"{len(rs)}, {len(ls)}")
    tab = [["all", len(ce), ce.mean(), (ce.mean() - 1) * E5, ce.std(ddof=1) * E5],
           ["rods", rod.sum(), ce[rod].mean(), (ce[rod].mean() - 1) * E5, ce[rod].std(ddof=1) * E5],
           ["solutions", (~rod).sum(), ce[~rod].mean(), (ce[~rod].mean() - 1) * E5,
            ce[~rod].std(ddof=1) * E5],
           ["series, rods", len(rs), np.mean(rs), (np.mean(rs) - 1) * E5, np.std(rs, ddof=1) * E5],
           ["series, solutions", len(ls), np.mean(ls), (np.mean(ls) - 1) * E5, np.std(ls, ddof=1) * E5],
           ["the sixteen chosen", 16, c16.mean(), (c16.mean() - 1) * E5, c16.std(ddof=1) * E5]]
    r.table(["set", "n", "mean C/E", "bias 1e-5", "sd 1e-5"], tab, ["s", "d", ".5f", "+.0f", ".0f"])
    r.kv("lowest and highest series mean", f"{min(sm.values()):.5f}, {max(sm.values()):.5f}")
    r.line()
    r.line("rods against solutions (difference, its standard error: 1e-5)")
    t16 = [i for i in i16 if rod[i]], [i for i in i16 if not rod[i]]
    tab = []
    for lab, a, b in (("the sixteen", ce[t16[0]], ce[t16[1]]), ("by series", rs, ls)):
        dif, se, t, dof, p, pu = two_means(a, b)
        tab.append([lab, dif * E5, se * E5, t, dof, stats.t.ppf(0.975, dof), p, pu])
    r.table(["", "diff", "std. err.", "t", "dof", "t needed", "prob.", "prob. (*)"],
            tab, ["s", "+.0f", ".0f", "+.2f", "d", ".2f", ".2f", ".2f"])
    r.line("(*) without assuming that the two kinds scatter equally")
    r.line()
    m, s = c16.mean(), c16.std(ddof=1)
    half = stats.t.ppf(0.975, 15) * s * math.sqrt(1 + 1 / 16)
    inside = np.abs(ce - m) <= half
    r.line("the prediction of the sixteen for one new experiment (95 %)")
    r.kv("interval", f"{(m - 1) * E5:+.0f} +- {half * E5:.0f} x 1e-5")
    r.kv("experiments of the table inside", f"{inside.sum()} of {len(ce)}")
    r.kv("share", inside.mean(), ".3f")
    rest = np.delete(inside, i16)
    r.kv("share of the others, without the sixteen", rest.mean(), ".3f")
    r.kv("half width from the 252 (1.97 x sd)",
         stats.t.ppf(0.975, len(ce) - 1) * ce.std(ddof=1) * math.sqrt(1 + 1 / len(ce)) * E5, ".0f",
         "x 1e-5")
    r.kv("VIII.1 minus VIII.0, the sixteen", (ce[i16] - ce80[i16]).mean() * E5, "+.1f", "x 1e-5")
    r.kv("VIII.1 minus VIII.0, all", (ce - ce80).mean() * E5, "+.1f", "x 1e-5")
    r.save("companion/ch16/expected/l_series.txt")


# --------------------------------------------------------- bound, collapse
PAT = re.compile(r"k = ([\d.]+) \+- ([\d.]+)")
NAMES = ("meat", "clad", "water", "extra")


def bound_runs(name="results-cell-bound-free.txt"):
    """The runs of one result file of the Chapter 9 Monte Carlo."""
    runs = []
    with open(os.path.join(FOLDER, name), encoding="utf-8") as fh:
        for line in fh:
            m = PAT.search(line)
            if m:
                opt = dict(p.split("=") for p in line.split("->")[0].split() if "=" in p)
                runs.append({"bound": opt.get("sab", "1") == "1", "seed": int(opt["seed"]),
                             "ec": (float(opt.get("ec1", "nan")), float(opt.get("ec2", "nan"))),
                             "k": float(m.group(1)), "s": float(m.group(2)), "t": {},
                             "N": int(opt["n"]) * int(opt["act"])})
            elif runs and line.split():
                p = line.split()
                runs[-1]["t"][p[0], int(p[1][1]) - 1] = {p[i]: float(p[i + 1])
                                                          for i in range(2, len(p) - 1, 2)}
    return runs


def absorbed(t):
    return t["a5"] + t["c8"] + t["f8"] + t["oth"]


def mean_tally(runs):
    out = {}
    for key in runs[0]["t"]:
        a = [x["t"][key] for x in runs]
        out[key] = {q: float(np.mean([v[q] for v in a])) for q in a[0] if all(q in v for v in a)}
    return out


def mean_k(runs):
    return float(np.mean([x["k"] for x in runs])), math.sqrt(sum(x["s"] ** 2 for x in runs)) / len(runs)


def out_bound():
    runs = bound_runs()
    lib = cell_library()
    w = dict(zip(NAMES, lib["widths"]))
    b, f = [x for x in runs if x["bound"]], [x for x in runs if not x["bound"]]
    r = Report()
    r.line("Continuous-energy Monte Carlo of the cell: hydrogen bound and free")
    r.table(["hydrogen", "seed", "histories/1e6", "k", "std. err."],
            [["bound" if x["bound"] else "free", x["seed"], x["N"] / 1e6, x["k"], x["s"]] for x in runs],
            ["s", "d", ".0f", ".5f", ".5f"])
    tb, tf = mean_tally(b), mean_tally(f)
    rows = []
    for n in ("meat", "water"):
        sb, sf = (absorbed(t[n, 2]) / t[n, 2]["flux"] for t in (tb, tf))
        rows.append([f"Sigma_a thermal, {n}, 1/cm", sb, sf, (sf / sb - 1) * 100,
                     f"{float(lib[n].sig_a[2]):.5f}"])
    rows.append(["thermal flux x width, meat, cm", tb["meat", 2]["flux"], tf["meat", 2]["flux"],
                 (tf["meat", 2]["flux"] / tb["meat", 2]["flux"] - 1) * 100, "-"])
    (kb, skb), (kf, skf) = mean_k(b), mean_k(f)
    rows.append(["k-infinity", kb, kf, (kf / kb - 1) * 100, "-"])
    r.line()
    r.line("mean of the two seeds; below 0.625 eV, per source neutron")
    r.table(["quantity", "bound", "free", "free/bound %", "library"], rows,
            ["s", ".5f", ".5f", "+.2f", "s"])
    r.kv("k bound, free", f"{kb:.5f} +- {skb:.5f}, {kf:.5f} +- {skf:.5f}")
    r.kv("std. err. of the k change, %", math.hypot(skb / kb, skf / kf) * 100, ".3f")
    r.kv("library / bound: meat, water",
         f"{float(lib['meat'].sig_a[2]) / rows[0][1]:.3f}, {float(lib['water'].sig_a[2]) / rows[1][1]:.3f}")
    r.kv("library / free: meat, water",
         f"{float(lib['meat'].sig_a[2]) / rows[0][2]:.3f}, {float(lib['water'].sig_a[2]) / rows[1][2]:.3f}")
    r.save("companion/ch16/expected/l_bound.txt")


def group_balance(lib, res, g):
    """Absorption per group, production per group and flux x width per group,
    per neutron absorbed, of a characteristics solution."""
    h = g.widths()
    A, P = np.zeros((4, 3)), np.zeros(3)
    F = np.zeros((4, 3))
    for i, n in enumerate(NAMES):
        c = g.cell_mat == i
        fl = (res["phi"][c] * h[c][:, None]).sum(axis=0)
        F[i] = fl
        A[i] = fl * lib[n].sig_a
        P += fl * lib[n].nu_sig_f
    tot = A.sum()
    return A / tot, P / tot, F / tot


def out_collapse():
    runs = [x for x in bound_runs() if x["bound"]]
    t = mean_tally(runs)
    kmc, smc = mean_k(runs)
    lib = cell_library()
    g = cell_geom(lib)
    res = model.moc_slab(g, 16, tol=1e-10)
    A, P, F = group_balance(lib, res, g)
    Am = np.array([[absorbed(t[n, j]) for j in range(3)] for n in NAMES])
    tot = Am.sum()
    Pm = np.array([t["meat", j]["nuF"] for j in range(3)]) / tot
    Fm = np.array([[t[n, j]["flux"] for j in range(3)] for n in NAMES]) / tot
    Am = Am / tot
    # neutrons that leave group 1 and group 2 downwards, per unit flux
    rem = lambda a, f: np.array([(1 - a.sum(axis=0)[0]) / f.sum(axis=0)[0],
                                 a.sum(axis=0)[2] / f.sum(axis=0)[1]])
    R, Rm = rem(A, F), rem(Am, Fm)
    scale = Rm / R

    def solve(absorb, transfer):
        """Library with the Monte Carlo constants put in: absorption and
        production of the groups in `absorb`, transfers if `transfer`."""
        new = dict(lib)
        for i, n in enumerate(NAMES):
            m = lib[n]
            sa, nf = m.sig_a.copy(), m.nu_sig_f.copy()
            sc = m.scat.copy()
            for j in absorb:
                sa[j] = Am[i, j] / Fm[i, j]
                if n == "meat":
                    nf[j] = Pm[j] / Fm[i, j]
            if transfer:
                sc[0, 1] *= scale[0]
                sc[1, 2] *= scale[1]
            for j in range(3):
                sc[j, j] = m.sig_t[j] - sa[j] - sum(sc[j, q] for q in range(3) if q != j)
            new[n] = model.mgmat(n, m.sig_t, sc, nf, m.chi)
        return float(model.moc_slab(cell_geom(new), 16, tol=1e-10)["k"])

    k0 = float(res["k"])
    r = Report()
    r.line("The 1 % of the cell: Monte Carlo collapsed to the three groups")
    r.kv("Monte Carlo, continuous energy", f"{kmc:.5f} +- {smc:.5f}")
    r.kv("three-group library, characteristics", k0, ".5f")
    r.kv("library relative to Monte Carlo", (k0 / kmc - 1) * 100, "+.2f", "%")
    r.line()
    r.table(["share of the absorptions, %", "G1", "G2", "G3"],
            [["library", *(A.sum(axis=0) * 100)], ["Monte Carlo", *(Am.sum(axis=0) * 100)]],
            ["s", ".1f", ".1f", ".1f"])
    r.table(["leaves the group downwards, 1/cm", "G1", "G2"],
            [["library", *R], ["Monte Carlo", *Rm], ["library / Monte Carlo", *(R / Rm)]],
            ["s", ".5f", ".5f"])
    r.kv("fast/thermal flux in the meat, library", F[0, 0] / F[0, 2], ".2f")
    r.kv("fast/thermal flux in the meat, Monte Carlo", Fm[0, 0] / Fm[0, 2], ".2f")
    r.kv("production / absorption of the meat in G3, library", P[2] / A[0, 2], ".4f")
    r.kv("the same, Monte Carlo", Pm[2] / Am[0, 2], ".4f")
    n5, n8 = lib["N"]["N5"], lib["N"]["N8"]
    xs = load(9, "common").xs3g("leu")[1]
    u = n5 * xs[0], n8 * xs[2]
    v = t["meat", 1]["a5"], t["meat", 1]["c8"] + t["meat", 1]["f8"]
    r.kv("U-235 share of uranium absorption in G2, library", u[0] / sum(u), ".2f")
    r.kv("the same, Monte Carlo", v[0] / sum(v), ".2f")
    r.line()
    r.line("k-infinity with Monte Carlo constants put into the library:")
    rows = [["library as it is", k0]]
    for lab, a, tr in (("G3 absorption, production", (2,), False),
                       ("G1 and G2 absorption, production", (0, 1), False),
                       ("all absorption, production", (0, 1, 2), False),
                       ("transfers only", (), True), ("everything", (0, 1, 2), True)):
        rows.append([lab, solve(a, tr)])
    r.table(["replaced", "k", "change %"], [[n, k, (k / k0 - 1) * 100] for n, k in rows],
            ["s", ".5f", "+.2f"])
    r.line("This does not test the Monte Carlo: its own constants are used.")
    r.save("companion/ch16/expected/l_collapse.txt")


def out_unresolved():
    r = Report()
    r.line("Neutrons absorbed in the unresolved resonance range of the fuel")
    r.line("(continuous-energy Monte Carlo of the cell, per 1000 absorbed)")
    rows = []
    for x in bound_runs("results-cell-unresolved.txt"):
        lo, hi = x["ec"]
        t = x["t"]["meat", 1]
        nuc, val = ("U-238", t["c8"] + t["f8"]) if lo > 10000 else ("U-235", t["a5"])
        rows.append([nuc, lo / 1000, hi / 1000, val * 1000, x["N"] / 1e6])
    r.table(["nuclide", "from keV", "to keV", "absorbed", "histories/1e6"], rows,
            ["s", ".2f", ".0f", ".2f", ".0f"])
    r.kv("both together, per 1000", sum(x[3] for x in rows), ".2f")
    r.save("companion/ch16/expected/l_unresolved.txt")


PARTS = {"budget": out_budget, "correlation": out_correlation, "row": out_row,
         "series": out_series, "bound": out_bound, "collapse": out_collapse,
         "unresolved": out_unresolved}

if __name__ == "__main__":
    for part in sys.argv[1:] or PARTS:
        PARTS[part]()
