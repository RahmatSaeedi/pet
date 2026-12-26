r"""Chapter 69 model: pure functions for cost, schedule, risk and isotope-production economics.

Nothing here reads a file. Inputs come from common.py (register group econ69 and other chapters' keys,
read by name). Raw strings only; no backslash command is built by hand.
"""
from __future__ import annotations

import math
from statistics import NormalDist

import numpy as np

ND = NormalDist()


def Phi(z: float) -> float:
    return ND.cdf(z)


def Phiinv(p: float) -> float:
    return ND.inv_cdf(p)


# ------------------------------------------------------------------ cost roll-up and estimate classes
def rollup(lines, epcm, owner):
    """Direct -> indirect (epcm on direct) -> owner (on direct + indirect). Returns dict in Mcu."""
    direct = sum(v for _, v in lines)
    indirect = epcm * direct
    own = owner * (direct + indirect)
    return {"direct": direct, "indirect": indirect, "owner": own, "base": direct + indirect + own}


def escalation_factor(profile, e, mid_year=True):
    """Spend-weighted escalation from the base date: sum_t s_t (1+e)^(t - 1/2) (mid-year) for t = 1..n."""
    return sum(s * (1.0 + e) ** ((t + 1) - (0.5 if mid_year else 0.0)) for t, s in enumerate(profile))


def lognormal_from_band(low, high, conf):
    """Lognormal whose P(1-c)/2 and P(1+c)/2 quantiles are low*E and high*E: returns (sigma, median_over_E)."""
    z = Phiinv(0.5 + conf / 2.0)
    lo, hi = 1.0 + low, 1.0 + high
    sigma = math.log(hi / lo) / (2.0 * z)
    med = math.sqrt(lo * hi)
    return sigma, med


def ln_quantile(med, sigma, p):
    return med * math.exp(sigma * Phiinv(p))


def ln_mean(med, sigma):
    return med * math.exp(0.5 * sigma * sigma)


def p_exceed_estimate(med, sigma):
    """P(actual > the point estimate E) for a lognormal with median med*E: 1 - Phi(ln(1/med)/sigma)."""
    return 1.0 - Phi(math.log(1.0 / med) / sigma)


def expected_overrun_ratio(med, sigma, budget=1.0):
    """E[(X - budget)+] / E for lognormal X with median med and log-sd sigma (units of the estimate E)."""
    d1 = (math.log(med / budget) + sigma * sigma) / sigma
    d2 = d1 - sigma
    return ln_mean(med, sigma) * Phi(d1) - budget * Phi(d2)


# ------------------------------------------------------------------ scaling
def scale_cost(c1, s1, s2, n):
    return c1 * (s2 / s1) ** n


def ols_loglog(sizes, costs):
    """Fit ln C = a + n ln S; returns n, a, se_n, se_a, resid_sd, cov_term (Sxx, mean_x)."""
    x = np.log(np.asarray(sizes, float))
    y = np.log(np.asarray(costs, float))
    nn = len(x)
    xb, yb = x.mean(), y.mean()
    sxx = float(((x - xb) ** 2).sum())
    n_ = float(((x - xb) * (y - yb)).sum() / sxx)
    a = float(yb - n_ * xb)
    res = y - (a + n_ * x)
    s = math.sqrt(float((res ** 2).sum()) / (nn - 2))
    return {"n": n_, "a": a, "se_n": s / math.sqrt(sxx), "se_a": s * math.sqrt(1.0 / nn + xb * xb / sxx),
            "s": s, "sxx": sxx, "xbar": float(xb), "N": nn}


def predict_se(fit, s_new):
    """Standard error of the fitted ln C at a new size (the mean line, not a new quote)."""
    x0 = math.log(s_new)
    return fit["s"] * math.sqrt(1.0 / fit["N"] + (x0 - fit["xbar"]) ** 2 / fit["sxx"])


# ------------------------------------------------------------------ correlated lognormal lines, batch quantiles
def sample_lines(rng, meds, sds, rho, n):
    """n histories of len(meds) lognormal lines; one common normal factor with weight sqrt(rho)."""
    k = len(meds)
    F = rng.standard_normal((n, 1))
    E = rng.standard_normal((n, k))
    Z = math.sqrt(rho) * F + math.sqrt(1.0 - rho) * E
    return np.asarray(meds)[None, :] * np.exp(Z * np.asarray(sds)[None, :])


def quantile_batches(x, p, batches):
    """Quantile p of a sample and its standard error from `batches` independent batches (batch means of the
    ESTIMATOR itself, which is skewed: no normal-theory formula is used)."""
    x = np.asarray(x)
    q = float(np.quantile(x, p))
    parts = np.array_split(x, batches)
    qs = np.array([np.quantile(b, p) for b in parts])
    return q, float(qs.std(ddof=1) / math.sqrt(len(parts)))


def mean_se(x):
    x = np.asarray(x)
    return float(x.mean()), float(x.std(ddof=1) / math.sqrt(len(x)))


def sample_risks(rng, register, n):
    """Total impact per history of independent discrete risks: Bernoulli(p) times lognormal(median, sd)."""
    tot = np.zeros(n)
    for _, p, med, sd in register:
        occ = rng.random(n) < p
        imp = med * np.exp(sd * rng.standard_normal(n))
        tot += occ * imp
    return tot


def risk_expected(register):
    return sum(p * med * math.exp(0.5 * sd * sd) for _, p, med, sd in register)


# ------------------------------------------------------------------ time value
def pv(x, r, t):
    return x / (1.0 + r) ** t


def annuity(r, n):
    return n if r == 0 else (1.0 - (1.0 + r) ** (-n)) / r


def crf(r, n):
    return 1.0 / n if r == 0 else r / (1.0 - (1.0 + r) ** (-n))


def real_rate(r, e):
    return (1.0 + r) / (1.0 + e) - 1.0


def sinking_over_liability(r, T):
    """Chapter 68 relation (its eq. sinking): P / L = r / ((1+r)^T - 1)."""
    return 1.0 / T if r == 0 else r / ((1.0 + r) ** T - 1.0)


def npv(flows, r):
    """flows[t] at the end of year t, t = 0,1,..."""
    return sum(f / (1.0 + r) ** t for t, f in enumerate(flows))


def irr(flows, lo=-0.9, hi=1.0, it=200):
    f = lambda r: npv(flows, r)
    a, b = lo, hi
    fa, fb = f(a), f(b)
    if fa * fb > 0:
        return float("nan")
    for _ in range(it):
        mid = 0.5 * (a + b)
        fm = f(mid)
        if fa * fm <= 0:
            b, fb = mid, fm
        else:
            a, fa = mid, fm
    return 0.5 * (a + b)


def levelized(costs, units, r):
    """PV of costs over PV of units; both streams indexed by year from 0 (end-of-year convention)."""
    num = sum(c / (1.0 + r) ** t for t, c in enumerate(costs))
    den = sum(u / (1.0 + r) ** t for t, u in enumerate(units))
    return num / den


# ------------------------------------------------------------------ delivered activity
LN2 = math.log(2.0)


def decay_factor(t_h, half_life_min):
    return math.exp(-LN2 * (t_h * 60.0) / half_life_min)


def delivered_per_eob(synthesis_min, decay_corr_yield, transport_h, half_life_min):
    """Fraction of the end-of-bombardment activity that reaches the clinic: synthesis decay x yield x transport decay."""
    return decay_corr_yield * decay_factor(synthesis_min / 60.0, half_life_min) * decay_factor(transport_h, half_life_min)


def cost_per_dose(capex, fixed, var, life, r, doses):
    return (capex * 1e6 * crf(r, life) + fixed * 1e6) / doses + var


# ------------------------------------------------------------------ maintenance policy with discounting
def weib_surv(t, eta, k):
    return math.exp(-((t / eta) ** k))


def disc_age_eac(T, eta, k, cp, cf, rh, n=3000):
    """Equivalent cost per operating hour of an age-replacement policy with discount rate rh per operating hour.
    V = [cf int_0^T e^{-rh t} f dt + cp e^{-rh T} R(T)] / (1 - [int_0^T e^{-rh t} f dt + e^{-rh T} R(T)]);  EAC = rh V."""
    h = T / n
    i_f = 0.0
    for i in range(n):
        t0, t1 = i * h, (i + 1) * h
        tm = 0.5 * (t0 + t1)
        dF = weib_surv(t0, eta, k) - weib_surv(t1, eta, k)
        i_f += math.exp(-rh * tm) * dF
    RT = weib_surv(T, eta, k)
    num = cf * i_f + cp * math.exp(-rh * T) * RT
    den = 1.0 - (i_f + math.exp(-rh * T) * RT)
    return rh * num / den if rh > 0 else None


def golden(f, lo, hi, tol=1e-6, it=200):
    g = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = lo, hi
    c, d = b - g * (b - a), a + g * (b - a)
    fc, fd = f(c), f(d)
    for _ in range(it):
        if abs(b - a) < tol * max(1.0, abs(a)):
            break
        if fc < fd:
            b, d, fd = d, c, fc
            c = b - g * (b - a)
            fc = f(c)
        else:
            a, c, fc = c, d, fd
            d = a + g * (b - a)
            fd = f(d)
    return 0.5 * (a + b)


# ------------------------------------------------------------------ allocation
def allocate(total, key):
    s = sum(key)
    return [total * k / s for k in key]


# ------------------------------------------------------------------ schedule network (vectorised CPM)
class Net:
    """The chain network of Chapter 62 as arrays: tasks in a topological order, predecessor index lists."""

    def __init__(self, tasks):
        names = [t[0] for t in tasks]
        order, seen = [], set()
        preds = {t[0]: list(t[2]) for t in tasks}

        def visit(n):
            if n in seen:
                return
            for p in preds[n]:
                visit(p)
            seen.add(n)
            order.append(n)

        for n in names:
            visit(n)
        self.names = order
        self.idx = {n: i for i, n in enumerate(order)}
        self.dur = np.array([dict((t[0], t[1]) for t in tasks)[n] for n in order], float)
        self.pred = [[self.idx[p] for p in preds[n]] for n in order]
        succ = {n: [] for n in order}
        for n in order:
            for p in preds[n]:
                succ[p].append(n)
        self.sinks = [self.idx[n] for n in order if not succ[n]]

    def lengths(self, D):
        """Project length for each row of D (histories x tasks), D columns in self.names order."""
        N = D.shape[0]
        EF = np.zeros_like(D)
        for i in range(D.shape[1]):
            if self.pred[i]:
                es = np.max(EF[:, self.pred[i]], axis=1)
            else:
                es = np.zeros(N)
            EF[:, i] = es + D[:, i]
        return np.max(EF[:, self.sinks], axis=1), EF

    def critical_flags(self, D, EF, L, tol=1e-9):
        """Boolean (histories x tasks): task lies on a longest path (backward pass)."""
        N, K = D.shape
        LF = np.full((N, K), np.inf)
        for i in range(K - 1, -1, -1):
            if i in self.sinks:
                LF[:, i] = L
        for i in range(K - 1, -1, -1):
            ls = LF[:, i] - D[:, i]
            for p in self.pred[i]:
                LF[:, p] = np.minimum(LF[:, p], ls)
        TF = LF - EF
        return TF < tol


def tri_mean(a, c, b):
    return (a + c + b) / 3.0


def pert_mean(a, c, b):
    return (a + 4.0 * c + b) / 6.0


def tri_var(a, c, b):
    return (a * a + b * b + c * c - a * b - a * c - b * c) / 18.0


def pert_var(a, c, b):
    return ((b - a) / 6.0) ** 2


def sample_tri(rng, a, c, b, size):
    return rng.triangular(a, c, b, size)


def sample_pert(rng, a, c, b, size):
    """PERT: scaled beta with alpha = 1 + 4 (c - a)/(b - a), beta = 1 + 4 (b - c)/(b - a)."""
    al = 1.0 + 4.0 * (c - a) / (b - a)
    be = 1.0 + 4.0 * (b - c) / (b - a)
    return a + (b - a) * rng.beta(al, be, size)


def expected_delay(L, due):
    L = np.asarray(L)
    return float(np.maximum(L - due, 0.0).mean())


# ------------------------------------------------------------------ decision tree and lattice
def stream_npv(cashflows_per_year, r):
    """cashflows_per_year[t-1] at end of year t, t=1..n."""
    return sum(f / (1.0 + r) ** (t + 1) for t, f in enumerate(cashflows_per_year))


# [start: lattice]
def crr(V0, K, T, sigma, rf, delta, n, american=True):
    """CRR call on a value V paying a continuous yield delta, strike K.
    Returns (option value, exercise-now value V0-K, first-step p)."""
    dt = T / n
    u = math.exp(sigma * math.sqrt(dt))
    d = 1.0 / u
    p = (math.exp((rf - delta) * dt) - d) / (u - d)
    disc = math.exp(-rf * dt)
    vals = [max(V0 * u ** j * d ** (n - j) - K, 0.0) for j in range(n + 1)]
    for step in range(n - 1, -1, -1):
        new = []
        for j in range(step + 1):
            cont = disc * (p * vals[j + 1] + (1.0 - p) * vals[j])
            if american:
                cont = max(cont, V0 * u ** j * d ** (step - j) - K)
            new.append(cont)
        vals = new
    return vals[0], V0 - K, p
# [end: lattice]


def bs_call(V0, K, T, sigma, rf, delta):
    d1 = (math.log(V0 / K) + (rf - delta + 0.5 * sigma * sigma) * T) / (sigma * math.sqrt(T))
    d2 = d1 - sigma * math.sqrt(T)
    return V0 * math.exp(-delta * T) * Phi(d1) - K * math.exp(-rf * T) * Phi(d2)
