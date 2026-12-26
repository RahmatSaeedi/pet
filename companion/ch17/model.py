"""Chapter 17 model: sensitivity and uncertainty analysis.

Pure functions only; programs read the inputs (common.py) and print.

Contents, in the order of the chapter:
  * covariance algebra: covariance from standard deviations and correlations,
    the sandwich rule  var R = S^T C S  (Eq. sandwich), contributions,
    symmetric eigen-decomposition, Cholesky factor;
  * finite-difference sensitivities;
  * adjoint sensitivities: fixed-source problems (Eq. fixed-sens), the
    eigenvalue k (Ch 11 eq-ch11-sensitivity) and generalized perturbation
    theory for a ratio of reaction rates (Eq. gpt-sens);
  * sampling: correlated normal and lognormal samples, sample statistics,
    correlation and standardized regression coefficients;
  * representativity and generalized least-squares adjustment;
  * order statistics, Wilks sample sizes and the normal tolerance factor;
  * the Lu-177 yield of WE 17-2 and the ONB-margin model of WE 17-4.
"""
from __future__ import annotations

import math

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla
from scipy import stats


# ------------------------------------------------------------ covariance

def cov_from_sd_corr(sd, corr) -> np.ndarray:
    """C_ij = r_ij sd_i sd_j (Eq. cov-build)."""
    sd = np.asarray(sd, float)
    return np.asarray(corr, float) * np.outer(sd, sd)


def corr_from_cov(C):
    """Standard deviations and correlation matrix of a covariance matrix."""
    C = np.asarray(C, float)
    sd = np.sqrt(np.diag(C))
    return sd, C / np.outer(sd, sd)


def sandwich(S, C) -> float:
    """Variance of a linear response, S^T C S (Eq. sandwich)."""
    S = np.asarray(S, float)
    return float(S @ np.asarray(C, float) @ S)


def sandwich_matrix(Smat, C) -> np.ndarray:
    """Covariance of several responses, S C S^T (rows of Smat = responses)."""
    Smat = np.atleast_2d(np.asarray(Smat, float))
    return Smat @ np.asarray(C, float) @ Smat.T


def contributions(S, C) -> np.ndarray:
    """Matrix of terms S_i C_ij S_j; its sum is the sandwich variance."""
    S = np.asarray(S, float)
    return np.outer(S, S) * np.asarray(C, float)


def eig_sym(C):
    """Eigenvalues (descending) and orthonormal eigenvectors (columns) of a
    symmetric matrix (Eq. eigen)."""
    w, Q = np.linalg.eigh(np.asarray(C, float))
    order = np.argsort(w)[::-1]
    Q = Q[:, order]
    for j in range(Q.shape[1]):              # sign convention: largest entry > 0
        if Q[np.argmax(np.abs(Q[:, j])), j] < 0:
            Q[:, j] = -Q[:, j]
    return w[order], Q


def eig_2x2_sym(a: float, b: float, d: float):
    """Closed form for [[a, b], [b, d]]: eigenvalues (larger first) and the
    angle of the first eigenvector, tan(2 theta) = 2b / (a - d)."""
    m, h = (a + d) / 2, math.sqrt(((a - d) / 2) ** 2 + b * b)
    theta = 0.5 * math.atan2(2 * b, a - d)
    return m + h, m - h, theta


def cholesky_2x2(c11: float, c12: float, c22: float) -> np.ndarray:
    """Lower-triangular L with L L^T = C, by hand (Eq. chol2)."""
    l11 = math.sqrt(c11)
    l21 = c12 / l11
    l22 = math.sqrt(c22 - l21 * l21)
    return np.array([[l11, 0.0], [l21, l22]])


def is_psd(C, tol: float = 1e-14) -> bool:
    return bool(np.min(np.linalg.eigvalsh(np.asarray(C, float))) >= -tol)


# ------------------------------------------------------------ finite differences

def fd_forward(f, x: float, h: float) -> float:
    return (f(x + h) - f(x)) / h


def fd_central(f, x: float, h: float) -> float:
    return (f(x + h) - f(x - h)) / (2 * h)


def rel_sens_fd(f, x: float, eps: float, central: bool = True) -> float:
    """Relative sensitivity (dR/R)/(dx/x) by a relative step eps."""
    if central:
        return (f(x * (1 + eps)) - f(x * (1 - eps))) / (2 * eps * f(x))
    return (f(x * (1 + eps)) - f(x)) / (eps * f(x))


# ------------------------------------------------------------ adjoint: fixed source

def fixed_source_adjoint(A, c):
    """Adjoint (importance) of R = c.x for A x = b: solve A^T y = c."""
    return np.linalg.solve(np.asarray(A, float).T, np.asarray(c, float))


def fixed_source_dR(y, x, dA, db) -> float:
    """First-order change dR = y.(db - dA x) (Eq. fixed-sens)."""
    return float(y @ (np.asarray(db, float) - np.asarray(dA, float) @ x))


# ------------------------------------------------------------ adjoint: eigenvalue

def _dense(M):
    return M.toarray() if sp.issparse(M) else np.asarray(M, float)


def k_sens(sol: dict, dA, dF) -> float:
    """Relative sensitivity of k to a parameter p whose relative change gives
    dA = p dA/dp and dF = p dF/dp (Ch 11, eq-ch11-sensitivity):
    S_k = -k <phi+, (dA - lam dF) phi> / <phi+, F phi>."""
    k = sol["k"]
    lam = 1.0 / k
    phi, phia = sol["phi"], sol["phia"]
    num = phia @ ((dA - lam * dF) @ phi)
    return float(-k * num / (phia @ (sol["F"] @ phi)))


def gpt_adjoint(sol: dict, s):
    """Generalized adjoint Gamma of (A - lam F)^T Gamma = s with the
    normalisation Gamma.(F phi) = 0 (Eq. gamma). The source s must be
    orthogonal to phi (solvability, Ch 11 box in sec-ch11-i-linearity).
    Solved as a bordered (non-singular) system:
        [ M^T   F phi ] [Gamma]   [s]
        [(F phi)^T  0 ] [ mu  ] = [0]."""
    A, F, k, phi = sol["A"], sol["F"], sol["k"], sol["phi"]
    M = (sp.csr_matrix(A) - (1.0 / k) * sp.csr_matrix(F)).T
    fphi = sp.csr_matrix(F) @ phi
    n = M.shape[0]
    col = sp.csr_matrix(fphi.reshape(-1, 1))
    B = sp.bmat([[M, col], [col.T, None]], format="csc")
    rhs = np.concatenate([np.asarray(s, float), [0.0]])
    z = spla.spsolve(B, rhs)
    return z[:n], z[n]


def ratio_value(phi, h1, h2) -> float:
    return float((h1 @ phi) / (h2 @ phi))


def ratio_source(phi, h1, h2):
    """s = h1/<h1,phi> - h2/<h2,phi>; note s.phi = 0 (Eq. gpt-source)."""
    return h1 / (h1 @ phi) - h2 / (h2 @ phi)


def ratio_sens(sol: dict, gamma, h1, h2, dA, dF, dh1=None, dh2=None):
    """Relative sensitivity of R = <h1,phi>/<h2,phi> (Eq. gpt-sens):
    direct part <dh1,phi>/<h1,phi> - <dh2,phi>/<h2,phi>
    indirect part -Gamma.(dA - lam dF) phi. Returns (total, direct, indirect)."""
    phi = sol["phi"]
    lam = 1.0 / sol["k"]
    direct = 0.0
    if dh1 is not None:
        direct += float(dh1 @ phi) / float(h1 @ phi)
    if dh2 is not None:
        direct -= float(dh2 @ phi) / float(h2 @ phi)
    indirect = -float(gamma @ ((dA - lam * dF) @ phi))
    return direct + indirect, direct, indirect


def worth_sens(S0: float, k0: float, S1: float, k1: float,
               drho: float) -> float:
    """Relative sensitivity of a worth drho = 1/k0 - 1/k1 (Eq. worth-sens):
    d(drho)/drho = (S1/k1 - S0/k0) eps / drho."""
    return (S1 / k1 - S0 / k0) / drho


# ------------------------------------------------------------ sampling

def sample_normal(mean, C, n: int, rng) -> np.ndarray:
    """n samples (rows) of a multivariate normal via Cholesky: x = mu + L z."""
    L = np.linalg.cholesky(np.asarray(C, float))
    z = rng.standard_normal((n, len(mean)))
    return np.asarray(mean, float) + z @ L.T


def lognormal_params(mean: float, rel_sd: float):
    """mu, s of ln X for a lognormal X with given mean and relative sd
    (Eq. lognormal): s^2 = ln(1 + rel_sd^2), mu = ln(mean) - s^2/2."""
    s2 = math.log1p(rel_sd ** 2)
    return math.log(mean) - s2 / 2, math.sqrt(s2)


def sample_lognormal_factors(C_rel, n: int, rng) -> np.ndarray:
    """Multiplicative factors with mean 1 and relative covariance C_rel:
    ln-covariance ln(1 + C_rel_ij), ln-means -diag/2."""
    G = np.log1p(np.asarray(C_rel, float))
    mu = -np.diag(G) / 2
    return np.exp(sample_normal(mu, G, n, rng))


def sample_stats(x) -> dict:
    """Mean, sd (n-1), standard errors of the mean and of the sd
    (normal-theory se of sd = sd / sqrt(2 (n - 1)))."""
    x = np.asarray(x, float)
    n = len(x)
    m = float(x.mean())
    s = float(x.std(ddof=1))
    return {"n": n, "mean": m, "sd": s, "se_mean": s / math.sqrt(n),
            "se_sd": s / math.sqrt(2 * (n - 1))}


def pearson(x, y) -> float:
    return float(np.corrcoef(np.asarray(x, float), np.asarray(y, float))[0, 1])


def ranks(x) -> np.ndarray:
    return stats.rankdata(x)


def spearman(x, y) -> float:
    return pearson(ranks(x), ranks(y))


def src(X, y) -> np.ndarray:
    """Standardized regression coefficients of y on the columns of X."""
    X = np.asarray(X, float)
    y = np.asarray(y, float)
    Z = (X - X.mean(0)) / X.std(0, ddof=1)
    zy = (y - y.mean()) / y.std(ddof=1)
    coef, *_ = np.linalg.lstsq(Z, zy, rcond=None)
    return coef


# ------------------------------------------------------------ experiments

def representativity(SA, SE, C) -> float:
    """r_AE = S_A^T C S_E / sqrt(S_A^T C S_A  S_E^T C S_E) (Eq. repr)."""
    num = float(np.asarray(SA) @ C @ np.asarray(SE))
    return num / math.sqrt(sandwich(SA, C) * sandwich(SE, C))


def posterior_var_one(var_a: float, var_e_data: float, cov_ae: float,
                      var_e_meas: float) -> float:
    """Variance of response A after one experiment E (Eq. post-one):
    var_A - cov_AE^2 / (var_E,data + var_E,meas)."""
    return var_a - cov_ae ** 2 / (var_e_data + var_e_meas)


def gls_update(x, C, S, V, d):
    """Generalized least-squares adjustment (Eq. gls).
    x: prior parameters (relative changes, length n), C: their covariance,
    S: sensitivity matrix (m x n) of the m experiments, V: covariance of the
    measurements, d: measured minus calculated (relative, length m).
    Returns x', C', chi2 of the prior discrepancy and the gain matrix."""
    x = np.asarray(x, float)
    C = np.asarray(C, float)
    S = np.atleast_2d(np.asarray(S, float))
    V = np.atleast_2d(np.asarray(V, float))
    d = np.asarray(d, float)
    W = S @ C @ S.T + V
    Winv = np.linalg.inv(W)
    K = C @ S.T @ Winv
    xp = x + K @ (d - S @ x)
    Cp = C - K @ S @ C
    r = d - S @ x
    chi2 = float(r @ Winv @ r)
    return xp, Cp, chi2, K


# ------------------------------------------------------------ order statistics

def coverage_conf(N: int, gamma: float, m: int = 1) -> float:
    """Confidence that the m-th largest of N independent samples exceeds the
    gamma quantile (one-sided, Eq. wilks-m):
    beta = 1 - sum_{j=N-m+1}^{N} C(N, j) gamma^j (1 - gamma)^(N - j)."""
    if N < m:
        return 0.0
    return 1.0 - sum(math.comb(N, j) * gamma ** j * (1 - gamma) ** (N - j)
                     for j in range(N - m + 1, N + 1))


def coverage_conf_two_sided(N: int, gamma: float, m: int = 1) -> float:
    """Confidence that [m-th smallest, m-th largest] covers at least gamma of
    the population: the coverage is Beta(N - 2m + 1, 2m), so
    beta = 1 - I_gamma(N - 2m + 1, 2m) (Wilks 1941). For m = 1:
    1 - gamma^N - N (1 - gamma) gamma^(N - 1) (Eq. wilks-two)."""
    return float(1.0 - stats.beta.cdf(gamma, N - 2 * m + 1, 2 * m))


def wilks_n(gamma: float, beta: float, m: int = 1, two_sided: bool = False) -> int:
    """Smallest N with confidence >= beta."""
    f = coverage_conf_two_sided if two_sided else coverage_conf
    N = 2 * m if two_sided else m
    while f(N, gamma, m) < beta:
        N += 1
    return N


def wilks_first_order_closed(gamma: float, beta: float) -> float:
    """Real-valued N from 1 - gamma^N = beta: N = ln(1 - beta)/ln(gamma)."""
    return math.log(1 - beta) / math.log(gamma)


def normal_tolerance_k(n: int, gamma: float, beta: float) -> float:
    """One-sided normal tolerance factor: mean + k s exceeds the gamma
    quantile with confidence beta; k = t'_{beta}(n-1, z_gamma sqrt(n))/sqrt(n)
    (noncentral t; NIST/SEMATECH e-Handbook, tolerance intervals)."""
    zg = stats.norm.ppf(gamma)
    return float(stats.nct.ppf(beta, n - 1, zg * math.sqrt(n)) / math.sqrt(n))


# ------------------------------------------------------------ Lu-177 yield (WE 17-2)

BARN = 1.0e-24


def lu_rate(phi_th: float, g: float, sigma0_b: float, i0_b: float, f: float) -> float:
    """Capture rate per Lu-176 atom (1/s): phi_th (g sigma0 + I0/f), the
    Hogdahl form with the Westcott g (Ch 6, D-061)."""
    return phi_th * (g * sigma0_b + i0_b / f) * BARN


def lu177_per_atom(r: float, lam: float, t: float, burn: float = 0.0) -> float:
    """Lu-177 atoms per initial Lu-176 atom at the end of an irradiation of
    length t, with target burn-up (two-member Bateman, Ch 4):
    r/(Lam - r) (e^-rt - e^-Lam t), Lam = lam + burn, the decay constant plus
    the capture rate per Lu-177 atom (burn = 0: capture neglected)."""
    loss = lam + burn
    return r / (loss - r) * (math.exp(-r * t) - math.exp(-loss * t))


def lu177_dlnA_dlnr(r: float, lam: float, t: float) -> float:
    """Relative sensitivity of the EOB activity to the rate r (Eq. lu-sens):
    1 + r/(lam - r) - r t e^-rt / (e^-rt - e^-lam t)."""
    a, b = math.exp(-r * t), math.exp(-lam * t)
    return 1 + r / (lam - r) - r * t * a / (a - b)


def lu177_dlnA_dlnburn(r: float, lam: float, t: float, burn: float) -> float:
    """Relative sensitivity of the EOB activity to the capture rate of one
    Lu-177 atom (Lam = lam + burn): burn (t e^-Lam t/(e^-rt - e^-Lam t) -
    1/(Lam - r)); always negative."""
    loss = lam + burn
    a, b = math.exp(-r * t), math.exp(-loss * t)
    return burn * (t * b / (a - b) - 1 / (loss - r))


# ------------------------------------------------------------ ONB margin (WE 17-4)

def bergles_rohsenow_dTsat(q_W_m2: float, p_bar: float) -> float:
    """Wall superheat at the onset of nucleate boiling from the SI form of
    the Bergles-Rohsenow correlation, solved for T_w - T_sat (K):
    q = 1082.9 p^1.156 [1.8 (T_w - T_sat)]^(2.16 / p^0.0234)
    (PLTEMP/ANL 4.2 user guide, ANL/RERTR/TM-11-22 Rev. 1, App. IV)."""
    n = 2.16 / p_bar ** 0.0234
    return (q_W_m2 / (1082.9 * p_bar ** 1.156)) ** (1.0 / n) / 1.8


def dittus_boelter_h(re: float, pr: float, k: float, dh: float) -> float:
    """h = 0.023 Re^0.8 Pr^0.4 k / D_h (W/m2 K), Ch 13 box sec-ch13-d-coolant."""
    return 0.023 * re ** 0.8 * pr ** 0.4 * k / dh


def onb_margin(x: dict, props) -> dict:
    """Teaching ONB margin at the hot spot (A-325). x holds:
    P_W, flow_m3h, T_in, p_bar, gap_m, width_m, n_chan, heated_area_m2,
    f_q (hot-spot heat-flux factor), f_dT (hot-channel coolant-rise factor),
    z_frac (fraction of the hot-channel rise reached at the hot spot),
    fd (fraction of power deposited in the fuel), h_mult (multiplier on
    Dittus-Boelter), onb_mult (multiplier on the ONB superheat), T_sat.
    props(T, name) returns a water property at T (C).
    Returns the temperatures (C), the heat fluxes and the margin (K)."""
    A_ch = x["gap_m"] * x["width_m"]
    dh = 4 * A_ch / (2 * (x["gap_m"] + x["width_m"]))
    q_avg = x["P_W"] * x["fd"] / x["heated_area_m2"]
    q_hot = q_avg * x["f_q"]
    T_in = x["T_in"]
    rho_in = props(T_in, "rho")
    mdot = x["flow_m3h"] / 3600.0 * rho_in
    cp = props(T_in + 5.0, "cp") * 1.0e3
    dT_core = x["P_W"] / (mdot * cp)
    T_b = T_in + x["z_frac"] * x["f_dT"] * dT_core
    v = x["flow_m3h"] / 3600.0 / (x["n_chan"] * A_ch)
    rho, mu, k = props(T_b, "rho"), props(T_b, "mu"), props(T_b, "k")
    cpb = props(T_b, "cp") * 1.0e3
    re = rho * v * dh / mu
    pr = cpb * mu / k
    h = dittus_boelter_h(re, pr, k, dh) * x["h_mult"]
    T_w = T_b + q_hot / h
    dT_onb = bergles_rohsenow_dTsat(q_hot, x["p_bar"]) * x["onb_mult"]
    T_onb = x["T_sat"] + dT_onb
    return {"q_avg": q_avg, "q_hot": q_hot, "dT_core": dT_core, "T_b": T_b,
            "v": v, "dh": dh, "re": re, "pr": pr, "h": h, "T_w": T_w,
            "dT_onb": dT_onb, "T_onb": T_onb, "margin": T_onb - T_w}
