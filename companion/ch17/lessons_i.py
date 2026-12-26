"""Chapter 17 lesson i: the uncertainty budget of k by category (A-328),
and the limits of the linear (sandwich) picture: the slab responses with
the covariance scaled up five-fold in standard deviation.

Outputs: expected/l_kbudget.txt, l_limits.txt."""
from __future__ import annotations

import math

import numpy as np

import common as c
import model
from homayoun import data
from homayoun.report import Report


def kbudget():
    """Categories of the uncertainty of k of the teaching slab:
    data (sandwich, A-321); fabrication: U-235 mass per element (moves
    nu Sigma_f1, nu Sigma_f2 and the U-235 part of Sigma_a2 together) and
    water-gap width (as a uniform water-density change, Ch 13 void
    coefficient); water temperature (Ch 13 isothermal coefficient); model
    (teaching, Ch 10/11 gaps); Monte Carlo statistics (teaching)."""
    t = c.R("ch17.k_budget")
    Sk = c.sens_k()
    C = c.covariance()
    u_data = math.sqrt(model.sandwich(Sk, C))
    sh = c.thermal_shares()
    i1, i2, ia = (c.LABELS.index(x) for x in ("fuel nSf1", "fuel nSf2", "fuel Sa2"))
    S_mass = Sk[i1] + Sk[i2] + (sh["U-235 fission"] + sh["U-235 capture"]) * Sk[ia]
    u_mass = abs(S_mass) * t["u235_mass_rel"]
    gap = c.R("hrr.water_channel")
    void_pct = 100 * t["plate_gap_mm"] / gap
    k13 = load13_void()
    u_gap = abs(k13 * void_pct) * 1e-5
    a_iso = load13_iso()
    u_temp = abs(a_iso * t["temp_K"]) * 1e-5
    rows = [["nuclear data", "data", u_data],
            ["U-235 mass, all elements", "systematic", u_mass],
            ["water gap, all channels", "systematic", u_gap],
            ["water temperature", "random", u_temp],
            ["model (teaching)", "systematic", t["model_rel"]],
            ["Monte Carlo statistics", "random", t["mc_sd"]]]
    return rows, S_mass, void_pct, k13, a_iso


def load13_void() -> float:
    """Void coefficient of the HRR core (pcm per % void), Ch 13 lesson
    c (density/void), read by name from its output."""
    import os
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    f = os.path.join(root, "ch13", "expected", "void.txt")
    lines = open(f, encoding="utf-8").read().splitlines()
    head = [i for i, x in enumerate(lines) if "pcm per % void" in x][0]
    return float(lines[head + 2].split()[3])   # first row: 0.993 -> 0.988
    raise ValueError("void coefficient not found in Ch 13 output")


def load13_iso() -> float:
    """Isothermal temperature coefficient (pcm/K), Chapter 13, from the ANL
    benchmark coefficients of the register (alpha_f + alpha_w + alpha_d)."""
    return 1e5 * (data.reg("hrr.alpha_doppler") + data.reg("hrr.alpha_water_temperature")
                  + data.reg("hrr.alpha_water_density"))


def batch_solve(F, tol: float = 1e-10):
    """k and R_t of the teaching slab for many parameter vectors at once
    (rows of F): the finite-volume equations of common.solve, with the two
    tridiagonal systems of every power iteration solved for all samples
    together (Thomas algorithm). test_ch17_model.py compares it with
    common.solve."""
    F = np.asarray(F, float)
    msh = c.mesh()
    h, im, n = msh.dx, msh.imat.ravel(), msh.n
    names = [m.name for m in msh.mats]
    base = c.base_constants()
    m_of = np.array(["fuel" if names[q] == "fuel" else "water" for q in im])
    val = {}
    for j, (_, mat, fld, g) in enumerate(c.PARAMS):
        val[mat, fld, g] = base[mat][fld][g] * F[:, j]
    zero = np.zeros(len(F))

    def field(fld, g):
        return np.array([val.get((mm, fld, g), zero) for mm in m_of])   # cells x samples
    bz2 = c.transverse_b2()
    s12, nsf = field("s12", 0), [field("nsf", 0), field("nsf", 1)]
    fac = []
    for g in range(2):
        D = field("D", g)
        half = h[:, None] / (2 * D)
        cf = 1.0 / (half[:-1] + half[1:])
        d = (field("sa", g) + D * bz2 + (s12 if g == 0 else 0.0)) * h[:, None]
        d[:-1] += cf
        d[1:] += cf
        d[-1] += 2 * D[-1] / h[-1]                       # zero flux outside
        # forward elimination is the same in every iteration: keep it
        piv, low = np.empty_like(d), np.empty_like(cf)
        piv[0] = d[0]
        for i in range(1, n):
            low[i - 1] = cf[i - 1] / piv[i - 1]
            piv[i] = d[i] - low[i - 1] * cf[i - 1]
        fac.append((piv, low, cf))

    def solve_group(g, q):
        piv, low, cf = fac[g]
        x = q * h[:, None]
        for i in range(1, n):
            x[i] += low[i - 1] * x[i - 1]
        x[-1] /= piv[-1]
        for i in range(n - 2, -1, -1):
            x[i] = (x[i] + cf[i] * x[i + 1]) / piv[i]
        return x
    k = np.ones(len(F))
    src = nsf[0] + nsf[1]
    for _ in range(2000):
        p1 = solve_group(0, src / k)
        p2 = solve_group(1, s12 * p1)
        new = nsf[0] * p1 + nsf[1] * p2
        kn = k * (new * h[:, None]).sum(0) / (src * h[:, None]).sum(0)
        done = np.max(np.abs(kn - k)) < tol and np.max(
            np.abs(new / new.max(0) - src / src.max(0))) < 1e-8
        k, src = kn, new
        if done:
            break
    trap = im == names.index("trap")
    flux = (p2[trap] * h[trap, None]).sum(0) / h[trap].sum()
    fis = (new * h[:, None]).sum(0) / c.nu_bar()
    return k, flux / fis


def limits():
    st = c.R("ch17.sampling")
    rng = np.random.default_rng(st["seed"] + 1)
    C = c.covariance()
    Ce = c.covariance_ext()
    Sk = c.sens_k_ext()
    SR = c.sens_ratio_ext()
    sol = c.base()
    k0, R0 = sol["k"], c.trap_ratio(sol)
    rows = []
    for scale in (1.0, 5.0):
        F = model.sample_normal(np.ones(c.NP), C * scale ** 2, st["n_limits"], rng)
        Y = np.column_stack(batch_solve(F))
        # fission-rate nu-bar (input of R only), drawn given the twelve
        Y[:, 1] *= c.nubar_weight_factors(F, "normal", st["seed"] + 7,
                                          scale)
        for name, col, base, S in (("k", 0, k0, Sk), ("R_t", 1, R0, SR)):
            sst = model.sample_stats(Y[:, col])
            sk = float(((Y[:, col] - sst["mean"]) ** 3).mean() / sst["sd"] ** 3)
            rows.append([f"x{scale:g}", name,
                         100 * math.sqrt(model.sandwich(S, Ce * scale ** 2)),
                         100 * sst["sd"] / base, 100 * sst["se_sd"] / base,
                         100 * (sst["mean"] / base - 1),
                         100 * sst["se_mean"] / base, sk])
    return rows


def main():
    rows, S_mass, void_pct, kv, a_iso = kbudget()
    r = Report()
    r.line("uncertainty budget of k of the teaching slab (relative, 1 sd):")
    r.table(["category", "kind", "u %"], [[a, b, 100 * x] for a, b, x in rows],
            ["s", "s", ".3f"])
    tot = math.sqrt(sum(x[2] ** 2 for x in rows))
    part = {k: math.sqrt(sum(x[2] ** 2 for x in rows if x[1] == k))
            for k in ("random", "data", "systematic")}
    r.kv("all in quadrature (%)", 100 * tot, ".3f")
    r.kv("parts: random, data, systematic (%)",
         "  ".join(f"{100 * part[k]:.3f}" for k in ("random", "data", "systematic")))
    r.kv("without the model row (%)",
         100 * math.sqrt(tot ** 2 - rows[4][2] ** 2), ".3f")
    r.kv("S of k to the U-235 mass", S_mass, "+.4f")
    r.kv("gap change as % void", void_pct, ".3f")
    r.kv("void coefficient used (pcm/% void)", kv, ".1f")
    r.kv("isothermal coefficient (pcm/K)", a_iso, ".2f")
    r.save("companion/ch17/expected/l_kbudget.txt")

    r = Report()
    r.line("sandwich against sampling when the input sd grows five-fold")
    n = c.R("ch17.sampling")["n_limits"]
    r.line(f"({n} samples each; shift = sample mean / base - 1):")
    r.table(["C scale", "resp.", "sandw %", "sample %", "se(sd) %", "shift %",
             "se %", "skew"], limits(),
            ["s", "s", ".3f", ".3f", ".3f", "+.3f", ".3f", "+.3f"])
    u5 = 5 * 100 * np.sqrt(np.diag(c.covariance()))
    r.line("input sd (%) after the factor five:")
    for a in (0, 4, 8):
        r.line("  ".join(f"{lab} {v:.1f}" for lab, v in
                         zip(c.LABELS[a:a + 4], u5[a:a + 4])))
    r.save("companion/ch17/expected/l_limits.txt")


if __name__ == "__main__":
    main()
