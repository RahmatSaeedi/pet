"""Chapter 17 lesson f: random sampling of the twelve slab parameters
(A-321, A-323): sample statistics, Cholesky and lognormal sampling,
comparison with the sandwich rule, and sensitivity measures computed
from the samples.

Outputs: expected/l_samplestats.txt, l_chol.txt, l_compare.txt;
plot data diagrams/data/ch17-hist.csv, ch17-sdconv.csv."""
from __future__ import annotations

import functools
import math

import numpy as np
from scipy import stats

import common as c
import model
from homayoun.report import Report, write_csv


def settings():
    return c.R("ch17.sampling")


def responses(f, dsa: float):
    s0 = c.solve(f, adjoint=False)
    s1 = c.solve(f, dsa, adjoint=False)
    return s0["k"], c.trap_ratio(s0), 1.0 / s0["k"] - 1.0 / s1["k"]


@functools.lru_cache(maxsize=None)
def run(kind: str = "normal", n: int | None = None, worth: bool = True):
    """Samples of (k, R, worth) for n parameter vectors; kind 'normal'
    (factors 1 + L z) or 'lognormal' (mean-1 factors with the same
    relative covariance)."""
    st = settings()
    n = st["n"] if n is None else n
    rng = np.random.default_rng(st["seed"])
    C = c.covariance()
    if kind == "normal":
        F = model.sample_normal(np.ones(c.NP), C, n, rng)
    else:
        F = model.sample_lognormal_factors(C, n, rng)
    dsa = c.R("ch17.target")["dsa2_trap"]
    out = []
    for f in F:
        if worth:
            out.append(responses(f, dsa))
        else:
            s0 = c.solve(f, adjoint=False)
            out.append((s0["k"], c.trap_ratio(s0), 0.0))
    out = np.array(out)
    # the fission-rate nu-bar (thirteenth input of R only): R scales with it
    fnu = c.nubar_weight_factors(F, kind, st["seed"] + 1000 + n)
    out[:, 1] *= fnu
    return np.column_stack([F, fnu]), out


def main():
    st = settings()
    C = c.covariance()
    sol = c.base()
    k0, R0 = sol["k"], c.trap_ratio(sol)
    dsa = c.R("ch17.target")["dsa2_trap"]
    w0 = 1.0 / k0 - 1.0 / c.solve(dsa2_trap=dsa, adjoint=False)["k"]
    Sk = c.sens_k()
    Ce = c.covariance_ext()
    Ske = c.sens_k_ext()
    SR = c.sens_ratio_ext()

    F, Y = run("normal")
    r = Report()
    r.line("first five samples of k (normal factors, fixed seed):")
    r.table(["sample", "k"], [[i + 1, Y[i, 0]] for i in range(5)], ["d", ".5f"])
    five = model.sample_stats(Y[:5, 0])
    r.kv("mean of five", five["mean"], ".5f")
    r.kv("sd of five (n - 1)", five["sd"], ".5f")
    r.kv("sd of five (n)", float(np.std(Y[:5, 0])), ".5f")
    r.kv("se of the mean", five["se_mean"], ".5f")
    r.kv("se of the sd", five["se_sd"], ".5f")
    r.line()
    Fb, Yb = run("normal", st["n_big"], False)
    sand = math.sqrt(model.sandwich(Sk, C)) * k0
    r.line("sample sd of k against the number of samples:")
    rows = []
    csv = []
    for n in (5, 10, 30, 59, 100, 300, 1000, 4000):
        sst = model.sample_stats(Yb[:n, 0])
        lo, hi = sst["sd"] * math.sqrt((n - 1) / stats.chi2.ppf(0.975, n - 1)), \
            sst["sd"] * math.sqrt((n - 1) / stats.chi2.ppf(0.025, n - 1))
        rows.append([n, sst["mean"], sst["sd"], sst["se_sd"], lo, hi])
        csv.append([n, sst["sd"] / sand, lo / sand, hi / sand])
    r.table(["n", "mean k", "sd k", "se(sd)", "95 % lo", "95 % hi"], rows,
            ["d", ".5f", ".5f", ".5f", ".5f", ".5f"])
    r.kv("sandwich sd of k (absolute)", sand, ".5f")
    r.kv("chi^2 quantiles, 4 dof: 0.025, 0.975",
         f"{stats.chi2.ppf(0.025, 4):.4f}  {stats.chi2.ppf(0.975, 4):.4f}")
    r.save("companion/ch17/expected/l_samplestats.txt")
    write_csv("diagrams/data/ch17-sdconv.csv", ["n", "ratio", "lo", "hi"], csv)

    i, j = c.LABELS.index("fuel nSf2"), c.LABELS.index("fuel Sa2")
    L = model.cholesky_2x2(C[i, i], C[i, j], C[j, j])
    z = np.array([1.0, -0.5])
    r = Report()
    r.line("Cholesky factor of the (nu Sigma_f2, Sigma_a2) covariance:")
    r.kv("L11, L21, L22 (%)",
         f"{100 * L[0, 0]:.4f}  {100 * L[1, 0]:.4f}  {100 * L[1, 1]:.4f}")
    LLt = L @ L.T
    r.kv("max |L L^T - C|", float(np.max(np.abs(LLt - C[np.ix_([i, j], [i, j])]))),
         ".1e")
    x = L @ z
    r.kv("z = (1, -0.5) -> x = L z (%)", f"{100 * x[0]:+.4f}  {100 * x[1]:+.4f}")
    Lf = np.linalg.cholesky(C)
    r.kv("12 x 12: max |L L^T - C|", float(np.max(np.abs(Lf @ Lf.T - C))), ".1e")
    sdb, Rb = model.corr_from_cov(np.cov((Fb[:, :c.NP] - 1).T))
    sdc, Rc = model.corr_from_cov(C)
    r.kv("4000 samples: max |r_sample - r|", float(np.max(np.abs(Rb - Rc))), ".4f")
    r.kv("4000 samples: max |sd/sd_C - 1|", float(np.max(np.abs(sdb / sdc - 1))), ".4f")
    r.line()
    r.line("lognormal factors with mean 1 (Eq. lognormal):")
    rows = []
    for u in (0.05, 0.30, 0.60):
        mu, s = model.lognormal_params(1.0, u)
        rows.append([100 * u, mu, s, float(stats.norm.cdf(-1 / u)),
                     math.exp(mu + s * s / 2), math.exp(mu)])
    r.table(["u %", "mu", "s", "P(normal<0)", "mean", "median"], rows,
            [".0f", "+.5f", ".5f", ".2e", ".5f", ".5f"])
    r.save("companion/ch17/expected/l_chol.txt")

    Fl, Yl = run("lognormal")
    r = Report()
    r.line(f"{st['n']} samples of the 12 parameters and the fission-rate nu-bar:")
    rows = []
    for name, col, base, S, scale in (("k", 0, k0, Ske, k0), ("R", 1, R0, SR, R0)):
        sn, sl = model.sample_stats(Y[:, col]), model.sample_stats(Yl[:, col])
        rows.append([name, base, sn["mean"], sl["mean"],
                     100 * sn["sd"] / base, 100 * sl["sd"] / base,
                     100 * math.sqrt(model.sandwich(S, Ce))])
    r.table(["resp.", "base", "mean N", "mean LN", "sd N %", "sd LN %", "sandw %"],
            rows, ["s", ".5f", ".5f", ".5f", ".3f", ".3f", ".3f"])
    sw = model.sample_stats(Y[:, 2])
    r.kv("worth: base (pcm)", 1e5 * w0, ".3f")
    r.kv("worth: mean, sd of samples (pcm)", f"{1e5 * sw['mean']:.3f}  {1e5 * sw['sd']:.3f}")
    r.kv("se of the sample sd (%)", 100 * model.sample_stats(Y[:, 1])["se_sd"] / R0, ".3f")
    r.kv("sample correlation k, R", model.pearson(Y[:, 0], Y[:, 1]), "+.4f")
    r.line()
    r.line("sensitivity measures for R from the normal samples:")
    pr = [model.pearson(F[:, q], Y[:, 1]) for q in range(c.NP_EXT)]
    sr = [model.spearman(F[:, q], Y[:, 1]) for q in range(c.NP_EXT)]
    srcs = model.src(F, Y[:, 1])
    sdp = np.sqrt(np.diag(Ce))
    sdr = math.sqrt(model.sandwich(SR, Ce))
    lin = [SR[q] * sdp[q] / sdr for q in range(c.NP_EXT)]
    r.table(["parameter", "S u/u_R", "SRC", "Pearson", "Spearman"],
            [[c.LABELS_EXT[q], lin[q], srcs[q], pr[q], sr[q]]
             for q in range(c.NP_EXT)],
            ["s", "+.3f", "+.3f", "+.3f", "+.3f"])
    resid = Y[:, 1] - (R0 * (1 + (F - 1) @ SR))
    r.kv("linear model: R^2 of the samples",
         1 - float(np.var(resid)) / float(np.var(Y[:, 1])), ".5f")
    r.save("companion/ch17/expected/l_compare.txt")
    lo, hi = R0 * 0.95, R0 * 1.05
    edges = np.linspace(lo, hi, 31)
    hist, _ = np.histogram(Yb[:, 1], edges)
    sdR = sdr * R0
    mids = (edges[:-1] + edges[1:]) / 2
    dens = hist / (len(Yb) * (edges[1] - edges[0]))
    gauss = stats.norm.pdf(mids, R0, sdR)
    write_csv("diagrams/data/ch17-hist.csv", ["x", "dens", "gauss"],
              [[(m / R0 - 1) * 100, d * R0 / 100, g * R0 / 100]
               for m, d, g in zip(mids, dens, gauss)])
    # `ybar interval` wants the left edge of every bar and a closing edge
    write_csv("diagrams/data/ch17-hist-bars.csv", ["x", "dens"],
              [[(e / R0 - 1) * 100, d * R0 / 100]
               for e, d in zip(edges, np.append(dens, 0.0))])
    dev = 100 * (Yb[:, 1] / R0 - 1)
    sdp = 100 * sdr
    r = Report()
    r.line(f"histogram of R_t, {len(dev)} normal samples (deviation from base, %):")
    r.kv("sandwich sd (%), sample sd (%)", f"{sdp:.4f}  {dev.std(ddof=1):.4f}")
    r.kv("sample skewness", float(stats.skew(dev)), "+.3f")
    r.kv("beyond -3 sd, beyond +3 sd (count)",
         f"{int((dev < -3 * sdp).sum())}  {int((dev > 3 * sdp).sum())}")
    r.kv("expected per side (Gaussian)", len(dev) * stats.norm.sf(3), ".1f")
    for a, b in ((-3, -2), (2, 3)):
        n_ab = int(((dev >= a) & (dev < b)).sum())
        e_ab = len(dev) * (stats.norm.cdf(b / sdp) - stats.norm.cdf(a / sdp))
        r.kv(f"count in [{a:+d}, {b:+d}) %, Gaussian", f"{n_ab}  {e_ab:.1f}")
    r.save("companion/ch17/expected/l_hist.txt")


if __name__ == "__main__":
    main()
