"""Lesson d5: the G-P fit with parameters on their bounds.  Profile in d,
Jacobian singular values at the optimum, and 15 mfp extrapolation of the
equally good fits against the book's own Monte Carlo."""
import numpy as np
from scipy.optimize import least_squares

import common as C
import wall_runs as W
from common import m

CASES = [("water", 1.0), ("concrete", 1.0), ("iron", 1.0)]
NAMES = {"water": "آب", "concrete": "بتن", "iron": "آهن"}
X_FIT = np.array([0.5, 1, 2, 3, 4, 5, 7, 10])
D_GRID = [-2.0, -1.0, -0.5, 0.0, 0.5, 1.0, 2.0]
DELTA = 4.0    # (ج) chosen: about two standard errors in chi
XK_START = (3.0, 6.0, 10.0, 20.0, 40.0, 60.0)
X_OUT = 15.0


# [start: solve]
def tanh_term(X, Xk):
    """The normalised tanh factor T(X) multiplying d in K(X)."""
    t0 = np.tanh(-2.0)
    return (np.tanh(np.asarray(X) / Xk - 2.0) - t0) / (1.0 - t0)


def fit_pinned(X, B, d, par0):
    """Refit (b, c, a, Xk) with d held fixed; several Xk starts."""
    def res(p):
        return np.log(m.gp_buildup(X, p[0], p[1], p[2], p[3], d)) - np.log(B)
    best = None
    for xk in XK_START:
        r = least_squares(res, [par0[0], par0[1], par0[2], xk],
                          bounds=([1, 0, -0.5, 1], [20, 3, 0.5, 60]))
        if best is None or r.cost < best.cost:
            best = r
    p = tuple(best.x) + (d,)
    return p, float(np.max(np.abs(np.exp(best.fun) - 1.0)))


def chi2(par, X, B, rel_se):
    """Sum of squared misfits in units of the Monte Carlo standard error."""
    r = np.log(m.gp_buildup(X, *par)) - np.log(B)
    return float(np.sum((r / rel_se) ** 2))


def scaled_jacobian(par, X, B):
    """d ln B_model / d ln p_j at the data points (central differences)."""
    q = np.array(par, dtype=float)
    cols = []
    for j in range(5):
        h = 1e-6 * max(1.0, abs(q[j]))
        up, dn = q.copy(), q.copy()
        up[j] += h
        dn[j] -= h
        dl = np.log(m.gp_buildup(X, *up)) - np.log(m.gp_buildup(X, *dn))
        cols.append(dl / (2.0 * h) * abs(q[j]))
    return np.array(cols).T


def svd_report(par, X, B):
    J = scaled_jacobian(par, X, B)
    u, s, vt = np.linalg.svd(J)
    return s, vt[-1]


def equivalent(chis, delta=DELTA):
    """True for members whose chi2 is within delta of the smallest."""
    lo = min(chis)
    return [c2 <= lo + delta for c2 in chis]


def match_pair(par, d2, x1=1.0, x2=10.0):
    """Keep b and Xk; choose (c2, a2) so that K(x1), K(x2) are unchanged
    when d becomes d2 (two equations, two unknowns)."""
    b, c, a, xk, d = par
    y = [float(m.gp_k(x, c, a, xk, d)) - d2 * float(tanh_term(x, xk))
         for x in (x1, x2)]
    a2 = np.log(y[1] / y[0]) / np.log(x2 / x1)
    return (b, y[0] / x1**a2, a2, xk, d2)


def amplification(K, X):
    """d ln B / d K when K**X >> 1: X / K - 1 / (K - 1)."""
    return X / K - 1.0 / (K - 1.0)



def run_case(med, E):
    case = C.load_case(med, E)
    B = C.b_at(case, X_FIT)
    rel_se = np.interp(X_FIT, case["mfp"], case["se"] / case["B"])
    free, ferr = m.gp_fit(X_FIT, B)
    rows = [("free", free, ferr, chi2(free, X_FIT, B, rel_se))]
    for d in D_GRID:
        p, err = fit_pinned(X_FIT, B, d, free)
        rows.append((d, p, err, chi2(p, X_FIT, B, rel_se)))
    return case, B, rel_se, free, rows


def published(med, E=1.0, x=X_OUT):
    """Exposure buildup factor of NUREG/CR-5740, Table 3 (historical data)."""
    d = m.xs_data()["nureg5740"]["exposure_buildup"]
    return float(d[med][E][d["mfp"].index(x)])


def extrap_summary():
    """{medium: (lo, hi, published B)}: fit/published - 1 at 15 mfp over the
    chi2-equivalent family (the fits the data cannot tell apart)."""
    out = {}
    for med, E in CASES:
        case, B, rel_se, free, rows = run_case(med, E)
        b15 = published(med, E)
        vals = [float(m.gp_buildup(X_OUT, *p)) for _, p, _, _ in rows]
        eq = equivalent([c2 for _, _, _, c2 in rows])
        ev = [v / b15 - 1.0 for v, k in zip(vals, eq) if k]
        out[med] = (min(ev), max(ev), b15)
    return out


def main():
    r = C.Report()
    t0 = float(np.tanh(-2.0))
    r.line(f"tanh(-2) = {t0:.5f}; first-order gain 1 + tanh(-2) = "
           f"{1.0 + t0:.5f}")
    r.line("T(X) vs first order (1+t0) X/Xk (1 - t0 X/Xk), Xk = 33.81")
    r.table(["X", "T exact", "1st order", "2nd order"],
            [[x, float(tanh_term(x, 33.81)), (1 + t0) * x / 33.81,
              (1 + t0) * (x / 33.81) * (1 - t0 * x / 33.81)]
             for x in (1.0, 4.0, 10.0, 15.0)], [".0f", ".5f", ".5f", ".5f"])
    case, B, rel_se, free, rows = run_case("water", 1.0)
    r.line()
    r.line("Water 1 MeV, Xk fixed: match K at 1 and 10 mfp for new d")
    for d2 in (1.0, 0.5):
        q = match_pair(free, d2)
        K0 = np.asarray(m.gp_k(X_FIT, *free[1:]))
        K1 = np.asarray(m.gp_k(X_FIT, *q[1:]))
        B0 = np.asarray(m.gp_buildup(X_FIT, *free))
        B1 = np.asarray(m.gp_buildup(X_FIT, *q))
        r.line(f"d={d2:g}: c {q[1]:.4f} a {q[2]:.4f}; max |dK| "
               f"{np.max(np.abs(K1 - K0)):.5f}; max |B/B0-1| "
               f"{np.max(np.abs(B1 / B0 - 1)):.3%}")
    prof, ext, svd_rows = [], [], []
    for med, E in CASES:
        case, B, rel_se, free, rows = run_case(med, E)
        r.line()
        r.line(f"{med} {E:g} MeV: free fit b c a Xk d = "
               + " ".join(f"{v:.4f}" for v in free))
        r.line("relative MC se at the 8 points (%): "
               + " ".join(f"{100 * v:.2f}" for v in rel_se))
        r.table(["d", "b", "c", "a", "Xk", "d/Xk", "max err", "chi2"],
                [[("free" if k == "free" else f"{k:+.1f}")] + list(p[:3])
                 + (["-", "-"] if k == 0.0 else [p[3], p[4] / p[3]])
                 + [e, c2] for k, p, e, c2 in rows],
                ["s", ".3f", ".3f", ".4f", ".2f", ".4f", ".2%", ".2f"])
        s, v = svd_report(free, X_FIT, B)
        r.line("singular values (scaled J): "
               + " ".join(f"{x:.3e}" for x in s))
        r.line(f"sigma_min / sigma_max = {s[-1] / s[0]:.2e}")
        r.line("weakest direction (b c a Xk d): "
               + " ".join(f"{x:+.3f}" for x in v))
        d15 = W.load()["deep"][med]                 # long runs straight to 15 mfp
        b15, se15 = d15[f"B{X_OUT:g}"], d15[f"se_B{X_OUT:g}"] / d15[f"B{X_OUT:g}"]
        vals = [float(m.gp_buildup(X_OUT, *p)) for _, p, _, _ in rows]
        r.line(f"MC at {X_OUT:g} mfp: {b15:.2f}, rel se {se15:.1%}")
        r.line(f"fits {min(vals):.2f} to {max(vals):.2f}; spread max/min - "
               f"1 = {max(vals) / min(vals) - 1:.1%}")
        r.line("fit/MC - 1 at 15 mfp: "
               + " ".join(f"{v / b15 - 1:+.1%}" for v in vals))
        eq = equivalent([c2 for _, _, _, c2 in rows])
        ev = [v for v, k in zip(vals, eq) if k]
        bp = published(med, E)
        r.line(f"published B at 15 mfp {bp:.1f}: equivalent fits {min(ev) / bp - 1:+.1%} "
               f"to {max(ev) / bp - 1:+.1%}")
        r.line(f"equivalent (chi2 within {DELTA:g}): {sum(eq)} of {len(eq)}"
               f"; at 15 mfp {min(ev):.2f} to {max(ev):.2f}, spread "
               f"{max(ev) / min(ev) - 1:.1%}")
        ka, kb = (float(m.gp_k(X_OUT, *p[1:])) for p in (rows[0][1],
                                                         rows[1][1]))
        r.line(f"equivalent fits / MC - 1 at 15 mfp: "
               f"{min(v / b15 - 1 for v, k in zip(vals, eq) if k):+.1%} to "
               f"{max(v / b15 - 1 for v, k in zip(vals, eq) if k):+.1%}")
        r.line(f"K(15): free {ka:.4f}, d=-2 {kb:.4f}; amplification "
               f"{amplification(ka, X_OUT):.2f}; predicted dlnB "
               f"{amplification(ka, X_OUT) * (kb - ka):+.1%}")
        errs = [e for _, _, e, _ in rows]
        r.line(f"in-range max err over the family: {min(errs):.2%} to "
               f"{max(errs):.2%}")
        prof.append((med, E, rows))
        ext.append((med, bp, vals, eq))
        svd_rows.append((med, s, v))
    r.save("companion/ch33/expected/l_gpdegeneracy.txt")


if __name__ == "__main__":
    main()
