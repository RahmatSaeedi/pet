"""Lesson h2: uncertainty of a shielded response.  First-order propagation
through exp(-X) B(X) and a Monte Carlo over thickness, density and
composition (all spreads are teaching values, tag c)."""
import math
import os

import numpy as np

import common as C
from common import m
from homayoun.report import ROOT

MEDIUM, E0, X0 = "concrete", 1.0, 4.0
DEPTHS = [1.0, 2.0, 4.0, 7.0, 10.0]
#: (c) teaching spreads, relative one-sigma
S_T, S_RHO, S_W = 0.03, 0.04, 0.05
N_SAMPLES, SEED = 200000, 3339
PCT = [2.5, 16.0, 50.0, 84.0, 97.5]


def element_mu_rho():
    """mu/rho (cm2/g, no coherent) of each element of the concrete at E0."""
    c = m.nist_compound(MEDIUM)
    sym = [m.Z_SYMBOL[z] for z in c["mass_fraction_by_Z"]]
    w = np.array(list(c["mass_fraction_by_Z"].values()), dtype=float)
    mr = np.array([float(m.Medium(s, {s: 1.0}, 1.0).mu(E0)) for s in sym])
    return sym, w / w.sum(), mr


# [start: solve]
def log_T(case, X):
    """ln of exp(-X) B(X), B from the point-source table."""
    return -X + np.log(C.b_at(case, X))


def slope(case, X, h=0.05):
    """S = -d ln T / dX = 1 - d ln B / dX, by a central difference."""
    return float(log_T(case, X - h) - log_T(case, X + h)) / (2.0 * h)


def sample_lnX(n, rng, w, mr, which=("t", "rho", "w")):
    """ln(X / X0) for thickness, density and composition factors."""
    z = np.zeros(n)
    if "t" in which:
        z += rng.normal(0.0, S_T, n)
    if "rho" in which:
        z += rng.normal(0.0, S_RHO, n)
    if "w" in which:
        g = np.exp(rng.normal(0.0, S_W, (n, w.size)))
        wn = w * g / (w * g).sum(axis=1, keepdims=True)
        z += np.log(wn @ mr / float(w @ mr))
    return z
# [end: solve]


def skew(x):
    x = np.asarray(x)
    return float(np.mean((x - x.mean()) ** 3) / x.std() ** 3)


def parse_slab_b(mfp=4):
    """B slab at 4 mfp from the book's own l_slab.txt (concrete 1 MeV)."""
    for ln in open(os.path.join(ROOT, "companion/ch33/expected/l_slab.txt")):
        p = ln.split()
        if p[:3] == ["concrete", "1", "MeV"] and float(p[3]) == mfp:
            return float(p[4]), float(p[5])
    raise RuntimeError("l_slab.txt row not found")


def band(depths=(1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0, 8.0, 9.0, 10.0)):
    """(depth, 2.5 % and 97.5 % points of T / T0) for the figure."""
    case = C.load_case(MEDIUM, E0)
    _, w, mr = element_mu_rho()
    z = sample_lnX(N_SAMPLES, np.random.default_rng(SEED + 1), w, mr)
    out = []
    for X in depths:
        q = np.percentile(np.exp(log_T(case, X * np.exp(z)) - log_T(case, X)), [2.5, 97.5])
        out.append((X, float(q[0]), float(q[1])))
    return out


def main():
    case = C.load_case(MEDIUM, E0)
    sym, w, mr = element_mu_rho()
    med = m.make_medium(MEDIUM)
    mu, rho = float(med.mu(E0)), med.rho
    r = C.Report()
    r.line(f"Concrete {E0} MeV: mu {mu:.5f} /cm, rho {rho} g/cm3, "
           f"X0 = {X0:g} mfp -> t0 = {X0 / mu:.2f} cm")
    r.line(f"spreads (c): thickness {S_T:.0%}, density {S_RHO:.0%}, each "
           f"mass fraction {S_W:.0%}")
    rng = np.random.default_rng(SEED)
    zc = sample_lnX(N_SAMPLES, rng, w, mr, ("w",))
    r.line(f"sd of ln(mu/rho) from composition alone: {zc.std():.4f}")
    rse = float(np.interp(X0, case["mfp"], case["se"] / case["B"]))
    r.line(f"B({X0:g}) = {float(C.b_at(case, X0)):.4f}  (table, point source;"
           f" rel se {rse:.4f})")
    bm, bp_ = (float(C.b_at(case, X0 + d)) for d in (-0.05, 0.05))
    r.line(f"B(3.95) = {bm:.4f}, B(4.05) = {bp_:.4f}: d ln B/dX = "
           f"{math.log(bp_ / bm) / 0.1:.4f}, S = {slope(case, X0):.4f}")
    sg = math.sqrt(S_T ** 2 + S_RHO ** 2 + zc.std() ** 2)
    r.line(f"sd of ln X = sqrt(sum of squares) = {sg:.5f}; "
           f"exp only (B = 1): X sd = {X0 * sg:.4f}")
    r.line()
    rng = np.random.default_rng(SEED + 1)
    z = sample_lnX(N_SAMPLES, rng, w, mr)
    depth_rows, band = [], None
    for X in DEPTHS:
        S = slope(case, X)
        lt = log_T(case, X * np.exp(z))
        tt = np.exp(lt - log_T(case, X))
        sd_lin = S * X * z.std()
        q = np.percentile(tt, [2.5, 97.5])
        depth_rows.append((X, S, X * S, sd_lin, float(np.std(tt)),
                           float(np.mean(tt)), float(q[0]), float(q[1])))
    r.line("Response T = exp(-X) B(X) against depth (same samples each)")
    r.table(["X mfp", "S", "X*S", "sd lin", "sd MC", "mean", "2.5 %",
             "97.5 %"], [list(x) for x in depth_rows],
            [".0f", ".3f", ".3f", ".4f", ".4f", ".4f", ".3f", ".3f"])
    lt = log_T(case, X0 * np.exp(z))
    T = np.exp(lt - log_T(case, X0))
    r.line()
    r.line(f"Depth {X0:g} mfp, {N_SAMPLES} samples, T relative to nominal")
    pct = [(p, float(np.percentile(T, p))) for p in PCT]
    r.table(["pct", "T/T0"], [list(x) for x in pct], [".1f", ".4f"])
    r.line(f"mean T/T0 {T.mean():.4f}; median {np.median(T):.4f}; "
           f"mean-1 {T.mean() - 1:+.2%} (base nominal)")
    r.line(f"sd T/T0 {T.std():.4f}; sd ln T {lt.std():.4f}; "
           f"linear sd {slope(case, X0) * X0 * z.std():.4f}")
    v = math.exp(lt.std() ** 2)
    r.line(f"skewness: ln T {skew(lt):+.3f}, T {skew(T):+.3f}; lognormal "
           f"with the same sd: {(v + 2) * math.sqrt(v - 1):+.3f}")
    r.line(f"2.5 % is {pct[0][1] - 1:+.1%}, 97.5 % is {pct[4][1] - 1:+.1%}")
    shares = []
    for name, which in (("thickness", ("t",)), ("density", ("rho",)),
                        ("composition", ("w",))):
        zi = sample_lnX(N_SAMPLES, np.random.default_rng(SEED + 2), w, mr,
                        which)
        li = log_T(case, X0 * np.exp(zi))
        shares.append((name, float(li.var() / lt.var())))
    r.line()
    r.line("Variance share of ln T, one input at a time (base: all together)")
    r.table(["input", "share"], [[a, b] for a, b in shares], ["s", ".1%"])
    r.line(f"sum of shares {sum(b for _, b in shares):.1%}")
    bs, bs_se = parse_slab_b()
    bp = float(C.b_at(case, X0))
    r.line()
    r.line(f"Model difference: B slab {bs:.3f} (rel se {bs_se:.3f}) against "
           f"B point {bp:.3f}")
    r.line(f"slab/point - 1 = {bs / bp - 1:+.1%} (base: point); "
           f"band width 97.5/2.5 = {pct[4][1] / pct[0][1]:.3f}")
    b10, _ = parse_slab_b(10)
    p10 = float(C.b_at(case, 10.0))
    r.line(f"at 10 mfp: slab {b10:.2f}, point {p10:.2f}, slab/point - 1 = {b10 / p10 - 1:+.1%}")
    r.save("companion/ch33/expected/l_uncert.txt")


if __name__ == "__main__":
    main()
