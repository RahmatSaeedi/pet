"""Chapter 42 model: site-evaluation mathematics (teaching code, not a qualified tool).

Pure functions, no register access. Sections:
  1  Poisson exceedance and return period
  2  Gutenberg-Richter (untruncated and truncated), b-value estimation, moment
  3  ground-motion model (functional form, lognormal scatter)
  4  PSHA hazard integral by Gauss-Legendre quadrature, Monte Carlo, deaggregation
  5  fragility convolution (hazard to risk)
  6  extreme values: Gumbel, plotting positions, MLE, Fisher information, GEV
  7  wind: peak factor, gust factor, averaging-time reduction
  8  aircraft crash frequency, effective area
  9  explosion: scaled distance, overpressure curve
 10  single-degree-of-freedom oscillator (Newmark)
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq, minimize
from scipy.special import ndtr
from scipy.stats import genextreme

EULER = 0.5772156649015329
LN10 = math.log(10.0)

# ------------------------------------------------------------ 1  Poisson


def p_exceed(rate, t):
    """P(at least one event in t years) for a Poisson process of rate per year."""
    return -math.expm1(-rate * t)


def return_period_for(p, t):
    """The return period whose exceedance probability over t years is p."""
    return -t / math.log1p(-p)


def p_exactly(k, rate, t):
    mu = rate * t
    return math.exp(-mu) * mu ** k / math.factorial(k)


# ------------------------------------------------------------ 2  Gutenberg-Richter


def beta_of_b(b):
    return b * LN10


def gr_cdf(m, beta, m0, mu=math.inf):
    """CDF of the (truncated at mu) exponential magnitude law above m0."""
    m = np.asarray(m, dtype=float)
    num = 1.0 - np.exp(-beta * (m - m0))
    den = 1.0 - (math.exp(-beta * (mu - m0)) if mu != math.inf else 0.0)
    return num / den


def gr_pdf(m, beta, m0, mu=math.inf):
    m = np.asarray(m, dtype=float)
    den = 1.0 - (math.exp(-beta * (mu - m0)) if mu != math.inf else 0.0)
    return beta * np.exp(-beta * (m - m0)) / den


def gr_inv(u, beta, m0, mu=math.inf):
    den = 1.0 - (math.exp(-beta * (mu - m0)) if mu != math.inf else 0.0)
    return m0 - np.log1p(-np.asarray(u) * den) / beta


def gr_sample(rng, n, b, m0, mu=math.inf):
    return gr_inv(rng.random(n), beta_of_b(b), m0, mu)


def b_aki_utsu(mags, mc, dm=0.0):
    """Aki-Utsu maximum-likelihood b; dm is the magnitude bin width (0 = unbinned)."""
    mean = float(np.mean(mags))
    return math.log10(math.e) / (mean - (mc - dm / 2.0))


def b_se_aki(b, n):
    """Aki's standard error of the ML b-value: b / sqrt(n)."""
    return b / math.sqrt(n)


def b_mle_truncated(mags, m0, mu):
    """ML beta for the exponential truncated above at mu (solve mean equation)."""
    mean = float(np.mean(mags)) - m0
    d = mu - m0

    def g(beta):
        return 1.0 / beta - d * math.exp(-beta * d) / (1.0 - math.exp(-beta * d)) - mean

    beta = brentq(g, 1e-3, 40.0)
    return beta / LN10


def b_least_squares_cumulative(mags, mc, dm, mmax_bin=None):
    """Least-squares line through log10 N(>=M) at the bin edges (the textbook plot)."""
    mags = np.asarray(mags)
    top = mags.max() if mmax_bin is None else mmax_bin
    edges = np.arange(mc, top + 1e-9, dm)
    n = np.array([(mags >= e - 1e-9).sum() for e in edges])
    ok = n > 0
    slope, icpt = np.polyfit(edges[ok], np.log10(n[ok]), 1)
    return -slope, icpt


def moment_of(m):
    """Seismic moment in N m from moment magnitude (Hanks-Kanamori form)."""
    return 10.0 ** (1.5 * np.asarray(m) + 9.1)


def mean_moment(beta, m0, mu):
    """E[M0] per event for the truncated law (closed form); inf if mu is inf and beta<c."""
    c = 1.5 * LN10
    den = 1.0 - math.exp(-beta * (mu - m0))
    if mu == math.inf:
        return math.inf if beta <= c else 10 ** 9.1 * beta * math.exp(c * m0) / (beta - c) / 1.0
    return (10 ** 9.1) * beta * math.exp(beta * m0) * (math.exp((c - beta) * mu) - math.exp((c - beta) * m0)) / (c - beta) / den


# ------------------------------------------------------------ 3  ground motion

PERIODS = (0.0, 0.1, 0.2, 0.5, 1.0, 2.0)


def gmpe_mu_ln(m, r_epi, c, h=8.0):
    """ln of the median spectral acceleration (g): c0 + c1 (M-6) + c2 ln(R/10) + c3 (R-10).

    R = sqrt(r_epi^2 + h^2) is the distance to the source depth h (km)."""
    r = np.sqrt(np.asarray(r_epi, dtype=float) ** 2 + h * h)
    return c["c0"] + c["c1"] * (np.asarray(m) - 6.0) + c["c2"] * np.log(r / 10.0) + c["c3"] * (r - 10.0)


def p_gt(z, mu_ln, sigma):
    """P[Y > z] for lognormal Y with median exp(mu_ln) and log-standard-deviation sigma."""
    return 1.0 - ndtr((math.log(z) - mu_ln) / sigma)


# ------------------------------------------------------------ 4  PSHA


def gl(n, a, b):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * x + 0.5 * (b + a), 0.5 * (b - a) * w


# [start: nodes]
def source_nodes(src, nm, nr):
    """(m, wm*f_m, r, wr*f_r) tensors for one source."""
    m, wm = gl(nm, src["m0"], src["mu"])
    wm = wm * gr_pdf(m, beta_of_b(src["b"]), src["m0"], src["mu"])
    if src["kind"] == "disk":
        r, wr = gl(nr, 0.0, src["radius"])
        wr = wr * 2.0 * r / src["radius"] ** 2
    else:  # line: x along the fault, from the foot of the perpendicular
        x, wx = gl(nr, src["x1"], src["x2"])
        r = np.sqrt(src["d0"] ** 2 + x * x)
        wr = wx / (src["x2"] - src["x1"])
    return m, wm, r, wr
# [end: nodes]


def exceed_fraction(e, eps_max=None):
    """P[epsilon > e] for a standard normal epsilon, optionally truncated at +eps_max
    (the distribution renormalised on epsilon < eps_max)."""
    if eps_max is None:
        return 1.0 - ndtr(e)
    top = ndtr(eps_max)
    return np.clip((top - ndtr(e)) / top, 0.0, 1.0)


def hazard_source(src, z, c, nm=24, nr=24, sigma_scale=1.0, eps_max=None):
    """Annual exceedance rate of level z contributed by one source (quadrature)."""
    m, wm, r, wr = source_nodes(src, nm, nr)
    mu = gmpe_mu_ln(m[:, None], r[None, :], c, src.get("h", 8.0))
    p = exceed_fraction((math.log(z) - mu) / (c["sigma"] * sigma_scale), eps_max)
    return src["nu"] * float(np.einsum("i,j,ij->", wm, wr, p))


def hazard(sources, z, c, nm=24, nr=24, sigma_scale=1.0, eps_max=None):
    return sum(hazard_source(s, z, c, nm, nr, sigma_scale, eps_max) for s in sources)


def level_at_rate(zs, lams, target):
    """Interpolate ln z against ln lambda (decreasing) to the target rate."""
    lz, ll = np.log(zs), np.log(np.maximum(lams, 1e-300))
    order = np.argsort(ll)
    return float(np.exp(np.interp(math.log(target), ll[order], lz[order])))


def hazard_mc(sources, z, c, n, rng):
    """Monte Carlo estimate of the hazard: (lambda, standard error, n draws per source).
    The estimator is nu * (fraction of draws with Y > z), summed over sources."""
    tot, var = 0.0, 0.0
    for s in sources:
        mg = gr_sample(rng, n, s["b"], s["m0"], s["mu"])
        if s["kind"] == "disk":
            r = s["radius"] * np.sqrt(rng.random(n))
        else:
            x = s["x1"] + (s["x2"] - s["x1"]) * rng.random(n)
            r = np.sqrt(s["d0"] ** 2 + x * x)
        eps = rng.standard_normal(n)
        y = gmpe_mu_ln(mg, r, c, s.get("h", 8.0)) + c["sigma"] * eps
        hit = (y > math.log(z)).mean()
        tot += s["nu"] * hit
        var += s["nu"] ** 2 * hit * (1 - hit) / n
    return tot, math.sqrt(var)


def deaggregate(sources, z, c, mbins, rbins, nm=60, nr=60):
    """Fraction of lambda(z) from each (M, R) bin, plus mean M, R and epsilon.
    epsilon = (ln z - mu_ln)/sigma at each node (the number of sigmas the median must be raised)."""
    lam = np.zeros((len(mbins) - 1, len(rbins) - 1))
    sm = sr = se = 0.0
    tot = 0.0
    for s in sources:
        m, wm, r, wr = source_nodes(s, nm, nr)
        mu = gmpe_mu_ln(m[:, None], r[None, :], c, s.get("h", 8.0))
        e = (math.log(z) - mu) / c["sigma"]
        w = s["nu"] * wm[:, None] * wr[None, :] * (1.0 - ndtr(e))
        im = np.clip(np.digitize(m, mbins) - 1, 0, len(mbins) - 2)
        ir = np.clip(np.digitize(r, rbins) - 1, 0, len(rbins) - 2)
        for i in range(len(m)):
            for j in range(len(r)):
                lam[im[i], ir[j]] += w[i, j]
        tot += w.sum()
        sm += float((w * m[:, None]).sum())
        sr += float((w * r[None, :]).sum())
        se += float((w * e).sum())
    return lam / tot, sm / tot, sr / tot, se / tot, tot


# ------------------------------------------------------------ 5  fragility


def pf_numeric(zs, lams, a_m, beta_c):
    """Annual failure frequency  P_F = integral of lambda(a) f_c(a) da  (fragility density f_c),
    on a log-spaced hazard curve zs, lams (trapezoid in ln a)."""
    lz = np.log(zs)
    f = np.exp(-0.5 * ((lz - math.log(a_m)) / beta_c) ** 2) / (beta_c * math.sqrt(2 * math.pi))
    return float(np.trapezoid(np.asarray(lams) * f, lz))


def pf_power_law(k_, a_m, beta_c, lam_at_am):
    """Closed form for a power-law hazard lambda ~ a^-k: P_F = lambda(A_m) exp(k^2 beta^2 / 2)."""
    return lam_at_am * math.exp(0.5 * (k_ * beta_c) ** 2)


# ------------------------------------------------------------ 6  extremes


def gumbel_q(p_non, loc, scale):
    return loc - scale * np.log(-np.log(p_non))


def y_of_T(T):
    """Gumbel reduced variate of the T-year level."""
    return -math.log(-math.log1p(-1.0 / T))


def return_level(loc, scale, T):
    return loc + scale * y_of_T(T)


def gumbel_fit_mom(x):
    x = np.asarray(x, float)
    sc = x.std(ddof=1) * math.sqrt(6.0) / math.pi
    return x.mean() - EULER * sc, sc


def gumbel_fit_mle(x):
    x = np.asarray(x, float)
    mean = x.mean()

    def g(b):
        w = np.exp(-(x - x.min()) / b)
        return b - mean + (x * w).sum() / w.sum()

    b = brentq(g, 1e-4 * x.std(), 10 * x.std() + 1.0)
    w = np.exp(-(x - x.min()) / b)
    loc = x.min() - b * math.log(w.mean())
    return loc, b


PLOT_POS = {
    "weibull": lambda i, n: i / (n + 1.0),
    "hazen": lambda i, n: (i - 0.5) / n,
    "cunnane": lambda i, n: (i - 0.4) / (n + 0.2),
    "gringorten": lambda i, n: (i - 0.44) / (n + 0.12),
}


def gumbel_fit_pp(x, name):
    """Least-squares line of x on the reduced variate -ln(-ln p) with plotting position p."""
    xs = np.sort(np.asarray(x, float))
    n = len(xs)
    p = PLOT_POS[name](np.arange(1, n + 1), n)
    y = -np.log(-np.log(p))
    scale, loc = np.polyfit(y, xs, 1)
    return loc, scale


FISHER_INV = None


def gumbel_info_inverse():
    """Per-observation inverse Fisher information of (loc, scale), in units of scale^2:
    (6/pi^2) [[(1-g)^2 + pi^2/6, (1-g)], [(1-g), 1]]  (exact; derived in the lesson)."""
    g1 = 1.0 - EULER
    k = 6.0 / math.pi ** 2
    return k * np.array([[g1 * g1 + math.pi ** 2 / 6.0, g1], [g1, 1.0]])


def var_factor(y):
    """n Var(x_T)/scale^2 = 1.1087 + 0.5140 y + 0.6079 y^2 for the MLE of the Gumbel T-year level."""
    v = gumbel_info_inverse()
    return v[0, 0] + 2.0 * y * v[0, 1] + y * y * v[1, 1]


def gumbel_loglik(theta, x):
    loc, sc = theta
    if sc <= 0:
        return -1e300
    z = (np.asarray(x) - loc) / sc
    return float(np.sum(-math.log(sc) - z - np.exp(-z)))


def gumbel_fit_mle_hist(x, loc0, sc0, hist_years=0.0, k_exceed=0, thresh=None, exceed_vals=()):
    """MLE with systematic record x plus a historical period: hist_years long, in which only k values
    exceeded the threshold `thresh` (their values exceed_vals) and all others were below it."""
    x = np.asarray(x, float)

    def nll(th):
        loc, sc = th
        if sc <= 0.01:
            return 1e300
        ll = gumbel_loglik(th, x)
        if hist_years > 0:
            ll += (hist_years - k_exceed) * (-math.exp(-(thresh - loc) / sc))
            if k_exceed:
                ll += gumbel_loglik(th, np.asarray(exceed_vals))
        return -ll

    r = minimize(nll, [loc0, sc0], method="Nelder-Mead", options={"xatol": 1e-9, "fatol": 1e-12, "maxiter": 4000})
    return r.x[0], r.x[1]


def gev_return_level(mu, sigma, xi, T):
    p = -math.log1p(-1.0 / T)
    if abs(xi) < 1e-9:
        return mu - sigma * math.log(p)
    return mu + sigma / xi * (p ** (-xi) - 1.0)


def gev_nll(theta, x):
    mu, sigma, xi = theta
    if sigma <= 0:
        return 1e300
    return -float(np.sum(genextreme.logpdf(x, c=-xi, loc=mu, scale=sigma)))


def gev_profile(x, xis, start):
    """Profile log-likelihood in the shape: for each fixed xi, maximise over (loc, scale)."""
    out = []
    th = list(start)
    for xi in xis:
        r = minimize(lambda t: gev_nll((t[0], t[1], xi), x), th, method="Nelder-Mead",
                     options={"xatol": 1e-8, "fatol": 1e-10, "maxiter": 4000})
        th = list(r.x)
        out.append((xi, r.x[0], r.x[1], -r.fun))
    return out


# ------------------------------------------------------------ 7  wind


def peak_factor(n_eff):
    """Mean of the highest peak, in standard deviations, of a normal process that crosses its mean
    upwards n_eff times (Rice: n exp(-g^2/2) crossings of level g; Davenport's formula):
    g = sqrt(2 ln n) + gamma / sqrt(2 ln n). NOT the largest of n independent normal numbers."""
    a = math.sqrt(2.0 * math.log(n_eff))
    return a + EULER / a


def avg_variance_ratio(tau, t_int):
    """Variance of the tau-average over the point variance for exponential autocorrelation exp(-|s|/Ti):
    2 [x - 1 + exp(-x)] / x^2 with x = tau / Ti."""
    x = tau / t_int
    if x < 1e-8:
        return 1.0
    return 2.0 * (x - 1.0 + math.exp(-x)) / (x * x)


def gust_factor(tau, t_avg, turb_int, t_int):
    """G = 1 + g * I * sqrt(var ratio): gust of averaging time tau within a mean over t_avg."""
    n_eff = t_avg / (tau + 2.0 * t_int)
    return 1.0 + peak_factor(max(n_eff, 1.0001)) * turb_int * math.sqrt(avg_variance_ratio(tau, t_int))


# ------------------------------------------------------------ 8  aircraft


def effective_area(L, W, H, b, cot_phi, skid=0.0):
    """Effective area of a rectangular building [m2], DOE-STD-3014 form as printed in
    ORNL/TM-2018/778, Eqs. (1)-(3); flight perpendicular to the diagonal R:
    (b+R)(H cot(phi) + skid) + 2 L W b / R + L W."""
    R = math.hypot(L, W)
    return (b + R) * (H * cot_phi + skid) + 2.0 * L * W * b / R + L * W


# ------------------------------------------------------------ 9  explosion


def kg_overpressure_ratio(z):
    """Kinney-Graham incident overpressure ratio Ps/P0 against scaled distance Z (m/kg^(1/3))."""
    z = np.asarray(z, dtype=float)
    num = 808.0 * (1.0 + (z / 4.5) ** 2)
    den = np.sqrt((1.0 + (z / 0.048) ** 2) * (1.0 + (z / 0.32) ** 2) * (1.0 + (z / 1.35) ** 2))
    return num / den


def max_of_normals(n):
    """Mean of the largest of n independent standard normal numbers (numerical integral)."""
    x = np.linspace(-8.0, 9.0, 34001)
    pdf = np.exp(-x * x / 2) / math.sqrt(2 * math.pi)
    return float(np.trapezoid(x * n * pdf * ndtr(x) ** (n - 1), x))


def scaled_distance(r, w):
    return r / w ** (1.0 / 3.0)


def distance_for_overpressure(ps_over_p0, w):
    z = brentq(lambda zz: float(kg_overpressure_ratio(zz)) - ps_over_p0, 0.2, 200.0)
    return z * w ** (1.0 / 3.0)


# ------------------------------------------------------------ 10  oscillator


# [start: newmark]
def _newmark(load, dt, period, zeta, base):
    """Average-acceleration Newmark for
    u'' + 2 zeta w u' + w^2 u = f(t); returns u(t).
    base=True: f = -a_g(t) (ground acceleration); base=False: f = p(t)/m."""
    w = 2 * math.pi / period
    k, cd = w * w, 2 * zeta * w
    beta, gamma = 0.25, 0.5
    sgn = -1.0 if base else 1.0
    n = len(load)
    u = np.zeros(n)
    v = 0.0
    a = sgn * load[0]
    kh = k + gamma / (beta * dt) * cd + 1.0 / (beta * dt * dt)
    for i in range(1, n):
        dp = sgn * (load[i] - load[i - 1])
        dph = (dp + (1.0 / (beta * dt) + gamma / beta * cd) * v
               + (1.0 / (2 * beta)
                  + dt * (gamma / (2 * beta) - 1.0) * cd) * a)
        du = dph / kh
        dv = (gamma / (beta * dt) * du - gamma / beta * v
              + dt * (1.0 - gamma / (2 * beta)) * a)
        da = du / (beta * dt * dt) - v / (beta * dt) - a / (2 * beta)
        u[i] = u[i - 1] + du
        v += dv
        a += da
    return u
# [end: newmark]


def newmark_peak(acc, dt, period, zeta=0.05):
    """Pseudo-acceleration w^2 max|u| under base acceleration `acc` (a SA ordinate)."""
    w = 2 * math.pi / period
    return w * w * float(np.abs(_newmark(acc, dt, period, zeta, True)).max())



# ------------------------------------------------------------ 11  published relations (opened, see refs/ch42.bib)

# Akkar, Sandikkaya and Bommer (2014), Tables 3 and 4a, PGA, Joyner-Boore distance.
ABS14 = dict(a1=1.85329, a2=0.0029, a3=-0.02807, a4=-1.23452, a5=0.2529, a6=7.5, a7=-0.5096, c1=6.75, sigma=0.7146)


def abs14_mu_ln(m, r_jb):
    """ln of the median PGA (g) on rock (Vs30 = 750 m/s), strike-slip fault: Eq. (2) of the paper."""
    p = ABS14
    m = np.asarray(m, dtype=float)
    lin = np.where(m <= p["c1"], p["a2"], p["a7"])
    r = np.sqrt(np.asarray(r_jb, dtype=float) ** 2 + p["a6"] ** 2)
    return (p["a1"] + lin * (m - p["c1"]) + p["a3"] * (8.5 - m) ** 2
            + (p["a4"] + p["a5"] * (m - p["c1"])) * np.log(r))


def hazard_abs14(sources, z, nm=32, nr=32, sigma=None):
    """The same hazard integral with the published median (and sigma, unless given) instead of the teaching model."""
    sigma = ABS14["sigma"] if sigma is None else sigma
    tot = 0.0
    for s in sources:
        m, wm, r, wr = source_nodes(s, nm, nr)
        mu = abs14_mu_ln(m[:, None], r[None, :])
        tot += s["nu"] * float(np.einsum("i,j,ij->", wm, wr, 1.0 - ndtr((math.log(z) - mu) / sigma)))
    return tot
