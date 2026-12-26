"""Chapter 16 companion model: the computational methods of the chapter.

Pure helpers (no file output). Sections:
  1. ENDF-6 numbers and interpolation laws
  2. resonance reconstruction (adaptive linearization) and exact Doppler
     broadening of pointwise data (free-gas kernel)
  3. probability tables and Bondarenko factors
  4. random numbers and sampling
  5. multigroup slab Monte Carlo (k-eigenvalue and fixed source)
  6. multigroup slab method of characteristics (step characteristic)
  7. one- and two-group analytic nodal method in 1-D, with discontinuity
     factors
  8. depletion coupling (one fissile nuclide at constant power)
  9. verification helpers (manufactured solution, observed order) and
     statistics (C/E bias)
Every function is small and documented; the lesson programs call them.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np


# =========================================================== 1. ENDF numbers

def endf_float(field_text: str) -> float:
    """An 11-column ENDF number such as ' 2.530000-2' (no letter E)."""
    s = field_text.strip()
    if not s:
        return 0.0
    for i in range(len(s) - 1, 0, -1):
        if s[i] in "+-" and s[i - 1] not in "eE":
            return float(s[:i] + "e" + s[i:])
    return float(s)


def interp_law(x1: float, x2: float, y1: float, y2: float, x: float,
               law: int) -> float:
    """ENDF interpolation laws: 1 histogram, 2 lin-lin, 3 lin-log (y linear
    in ln x), 4 log-lin (ln y linear in x), 5 log-log."""
    if law == 1:
        return y1
    if law == 2:
        return y1 + (y2 - y1) * (x - x1) / (x2 - x1)
    if law == 3:
        return y1 + (y2 - y1) * math.log(x / x1) / math.log(x2 / x1)
    if law == 4:
        return y1 * math.exp(math.log(y2 / y1) * (x - x1) / (x2 - x1))
    if law == 5:
        return y1 * math.exp(math.log(y2 / y1) * math.log(x / x1)
                             / math.log(x2 / x1))
    raise ValueError(f"law {law}")


def tab1_eval(nbt, ints, xs, ys, x: float) -> float:
    """Evaluate a TAB1 record (NBT, INT, x, y) at x (1-based NBT as ENDF)."""
    if x <= xs[0]:
        return ys[0]
    if x >= xs[-1]:
        return ys[-1]
    hi = int(np.searchsorted(xs, x, side="right"))
    lo = hi - 1
    law = ints[-1]
    for b, l in zip(nbt, ints):
        if hi + 1 <= b:
            law = l
            break
    return interp_law(xs[lo], xs[hi], ys[lo], ys[hi], x, law)


def loglog_slope(x1, x2, y1, y2) -> float:
    """Exponent b of y = c x^b through two points."""
    return math.log(y2 / y1) / math.log(x2 / x1)


# ================================================= 2. reconstruction, Doppler

def linearize(f, e_lo: float, e_hi: float, tol: float, seeds=None,
              max_points: int = 200000):
    """RECONR-like adaptive linearization: start from the seed energies and
    halve every interval whose midpoint value differs from the straight line
    by more than tol (relative). Returns sorted energies and values."""
    inner = [e for e in (seeds or []) if e_lo < e < e_hi]
    grid = sorted(set([e_lo, e_hi] + inner))
    stack = [(grid[i], grid[i + 1]) for i in range(len(grid) - 1)][::-1]
    pts = {e: float(f(e)) for e in grid}
    out = [grid[0]]
    while stack:
        a, b = stack.pop()
        m = 0.5 * (a + b)
        fm = float(f(m))
        lin = 0.5 * (pts[a] + pts[b])
        if abs(fm - lin) > tol * abs(fm) and (b - a) > 1e-12 * b \
                and len(pts) < max_points:
            pts[m] = fm
            stack.append((m, b))
            stack.append((a, m))
        else:
            out.append(b)
    e = np.array(out)
    return e, np.array([pts[x] for x in out])


def max_relative_error(f, e: np.ndarray, s: np.ndarray, n_test: int = 7) -> float:
    """Largest relative error of the linear interpolant at n_test interior
    points of every interval."""
    worst = 0.0
    t = (np.arange(1, n_test + 1) / (n_test + 1))
    for a, b, fa, fb in zip(e[:-1], e[1:], s[:-1], s[1:]):
        x = a + (b - a) * t
        true = np.array([f(v) for v in x])
        lin = fa + (fb - fa) * t
        worst = max(worst, float(np.max(np.abs(lin - true) / np.abs(true))))
    return worst


def lorentz_points_estimate(gamma: float, tol: float, span: float) -> float:
    """Points needed to linearize a Lorentzian 1/(1+x^2) of full width gamma
    over +-span*gamma/2 with relative tolerance tol: with h^2 |f''|/(8 f) = tol
    and |f''/f| <= 2/(gamma/2)^2 near the peak, h = gamma sqrt(tol);
    the core (|x| < 1) needs ~ 1/sqrt(tol) points and the wings add
    ~ (2/sqrt(tol)) ln(span)."""
    return (1.0 + 2.0 * math.log(span)) / math.sqrt(tol)


def doppler_exact(e_out, e_pts, s_pts, awr: float, t_k: float, k_b: float,
                  n_quad: int = 4001, width: float = 6.0) -> np.ndarray:
    """Free-gas Doppler broadening of a linearly interpolated 0 K cross
    section (the SIGMA1 kernel). With alpha = awr/(k T), y = sqrt(alpha E),
    x = sqrt(alpha E'):
      sigma_T(y) = 1/(sqrt(pi) y^2) Int_0^inf x^2 sigma0(x)
                   [exp(-(x-y)^2) - exp(-(x+y)^2)] dx ."""
    alpha = awr / (k_b * t_k)
    e_out = np.atleast_1d(np.asarray(e_out, float))
    res = np.empty_like(e_out)
    for i, e in enumerate(e_out):
        y = math.sqrt(alpha * e)
        x0 = max(0.0, y - width)
        x = np.linspace(x0, y + width, n_quad)
        ep = x * x / alpha
        s0 = np.interp(ep, e_pts, s_pts, left=s_pts[0] * math.sqrt(e_pts[0] / max(ep[0], 1e-300))
                       if ep[0] > 0 else s_pts[0], right=s_pts[-1])
        # below the first tabulated energy continue as 1/v
        low = ep < e_pts[0]
        if np.any(low):
            s0 = np.where(low, s_pts[0] * np.sqrt(e_pts[0] / np.maximum(ep, 1e-300)), s0)
        ker = np.exp(-(x - y) ** 2) - np.exp(-(x + y) ** 2)
        res[i] = np.trapezoid(x * x * s0 * ker, x) / (math.sqrt(math.pi) * y * y)
    return res


def doppler_one_over_v(c: float, y: float, n_quad: int = 4001, width: float = 6.0) -> float:
    """Exact-kernel broadening of sigma = c/x (1/v) at y: returns c/y within
    quadrature error (the invariance proved in the lesson)."""
    x0 = max(0.0, y - width)
    x = np.linspace(x0, y + width, n_quad)
    x[0] = max(x[0], 1e-12)
    ker = np.exp(-(x - y) ** 2) - np.exp(-(x + y) ** 2)
    return float(np.trapezoid(x * x * (c / x) * ker, x) / (math.sqrt(math.pi) * y * y))


# =========================================== 3. probability tables, Bondarenko

def probability_table(sig_t: np.ndarray, sig_c: np.ndarray, du: np.ndarray,
                      n_bands: int, log_bands: bool = False) -> dict:
    """Probability table of a band of energies (equal-lethargy weights du):
    split the sigma_t values into n_bands bands, either of equal probability
    or of equal width in ln sigma_t (log_bands); each band keeps its
    probability and the conditional means of sigma_t and sigma_c."""
    order = np.argsort(sig_t)
    w = du[order] / du.sum()
    cum = np.cumsum(w)
    if log_bands:
        ls = np.log(sig_t[order])
        cuts = np.linspace(ls[0], ls[-1], n_bands + 1)[1:-1]
        edges = np.searchsorted(ls, cuts)
    else:
        edges = np.searchsorted(cum, np.arange(1, n_bands) / n_bands)
    groups = [g for g in np.split(np.arange(len(order)), edges) if len(g)]
    p, st, sc = [], [], []
    for g in groups:
        idx = order[g]
        ww = du[idx]
        p.append(ww.sum() / du.sum())
        st.append(float(np.sum(sig_t[idx] * ww) / ww.sum()))
        sc.append(float(np.sum(sig_c[idx] * ww) / ww.sum()))
    return {"p": np.array(p), "st": np.array(st), "sc": np.array(sc)}


def shielded_average(sig_t, sig_c, weight, sigma0: float) -> float:
    """Narrow-resonance (Bondarenko) average of sigma_c with flux
    1/(sigma_t + sigma0); weight = lethargy widths or band probabilities."""
    phi = 1.0 / (np.asarray(sig_t) + sigma0)
    w = np.asarray(weight)
    return float(np.sum(sig_c * phi * w) / np.sum(phi * w))


def bondarenko_f(sig_t, sig_c, du, sigma0: float) -> float:
    """Self-shielding factor f = shielded / infinite-dilution average."""
    inf = float(np.sum(sig_c * du) / np.sum(du))
    return shielded_average(sig_t, sig_c, du, sigma0) / inf


def interp_table_lnsigma0(table_s0, table_f, s0: float, log_f: bool = False) -> float:
    """Interpolate a Bondarenko factor linearly in ln sigma0 (log_f: ln f
    linear in ln sigma0)."""
    ls = np.log(np.asarray(table_s0, float))
    if log_f:
        return float(np.exp(np.interp(math.log(s0), ls, np.log(table_f))))
    return float(np.interp(math.log(s0), ls, table_f))


# ================================================== 4. random numbers, sampling

PM_A = 16807
PM_M = 2 ** 31 - 1


def lcg(seed: int, n: int, a: int = PM_A, c: int = 0,
        m: int = PM_M) -> list[int]:
    """Linear congruential generator x_{i+1} = (a x_i + c) mod m; returns the
    n integers after the seed."""
    out = []
    x = seed
    for _ in range(n):
        x = (a * x + c) % m
        out.append(x)
    return out


def lcg_uniform(seed: int, n: int, a: int = PM_A, c: int = 0, m: int = PM_M) -> list[float]:
    return [v / m for v in lcg(seed, n, a, c, m)]


def lcg_skip(seed: int, k: int, a: int = PM_A, m: int = PM_M) -> int:
    """Jump k steps ahead of a multiplicative LCG: x_k = a^k x_0 mod m
    (fast exponentiation: the basis of independent streams)."""
    return (pow(a, k, m) * seed) % m


def lcg_period(seed: int, a: int, c: int, m: int, limit: int = 10 ** 6) -> int:
    """Period of a small LCG by brute force (teaching sizes only)."""
    seen = {}
    x = seed
    for i in range(limit):
        if x in seen:
            return i - seen[x]
        seen[x] = i
        x = (a * x + c) % m
    return -1


def sample_discrete(p, xi: float) -> int:
    """Index i with cumulative probability P_{i-1} <= xi < P_i."""
    c = np.cumsum(p) / np.sum(p)
    return int(np.searchsorted(c, xi, side="right"))


def sample_maxwell_rejection(rng, t: float, n: int):
    """Maxwellian energy spectrum M(E) ~ sqrt(E) exp(-E/T) by rejection from
    the exponential e^{-E/(1.5 T)}/(1.5 T): returns samples and efficiency."""
    lam = 1.5 * t
    # envelope constant c = max M/g: M/g ~ sqrt(E) exp(-E/(3T)), max at E = 1.5 T
    def ratio(e):
        return np.sqrt(e / (1.5 * t)) * np.exp(-(e - 1.5 * t) / (3.0 * t))
    out = []
    tried = accepted = 0
    while len(out) < n:
        e = -lam * np.log(rng.random(n))
        u = rng.random(n)
        ok = u < ratio(e)
        tried += n
        accepted += int(ok.sum())
        out.extend(e[ok].tolist())
    return np.array(out[:n]), accepted / tried


def isotropic_mu(xi):
    """Direction cosine of an isotropic direction: mu = 2 xi - 1."""
    return 2.0 * np.asarray(xi) - 1.0


# ======================================================= 5. slab Monte Carlo

@dataclass
class MGMat:
    """Multigroup macroscopic data of one material (1/cm). scat[g, h] is the
    transfer g -> h (isotropic in the lab, transport-corrected)."""
    name: str
    sig_t: np.ndarray
    scat: np.ndarray
    nu_sig_f: np.ndarray
    chi: np.ndarray

    @property
    def sig_s(self) -> np.ndarray:
        return self.scat.sum(axis=1)

    @property
    def sig_a(self) -> np.ndarray:
        return self.sig_t - self.sig_s

    @property
    def G(self) -> int:
        return len(self.sig_t)


def mgmat(name, sig_t, scat, nu_sig_f=None, chi=None) -> MGMat:
    st = np.asarray(sig_t, float)
    G = len(st)
    sc = np.asarray(scat, float).reshape(G, G)
    nf = np.zeros(G) if nu_sig_f is None else np.asarray(nu_sig_f, float)
    ch = np.zeros(G) if chi is None else np.asarray(chi, float)
    if np.any(st - sc.sum(axis=1) < -1e-12):
        raise ValueError(f"{name}: scattering exceeds total")
    return MGMat(name, st, sc, nf, ch)


@dataclass
class SlabGeom:
    """1-D slab of cells: edges (cm), material index per cell, materials,
    boundary conditions 'reflect' or 'vacuum' at the left and right faces."""
    edges: np.ndarray
    cell_mat: np.ndarray
    mats: list
    left: str = "reflect"
    right: str = "vacuum"

    @property
    def n(self) -> int:
        return len(self.cell_mat)

    @property
    def G(self) -> int:
        return self.mats[0].G

    def widths(self) -> np.ndarray:
        return np.diff(self.edges)


def slab_geom(regions, left="reflect", right="vacuum") -> SlabGeom:
    """regions: [(material, width_cm, n_cells), ...] from left to right."""
    edges = [0.0]
    cm = []
    mats = []
    for mat, width, ncell in regions:
        ids = [id(m) for m in mats]          # identity: dataclass == compares arrays
        if id(mat) not in ids:
            mats.append(mat)
            ids.append(id(mat))
        idx = ids.index(id(mat))
        x0 = edges[-1]
        edges += list(x0 + width * np.arange(1, ncell + 1) / ncell)
        cm += [idx] * ncell
    return SlabGeom(np.array(edges), np.array(cm), mats, left, right)


def _tables(geom: SlabGeom):
    st = np.array([m.sig_t for m in geom.mats])               # (M, G)
    ss = np.array([m.sig_s for m in geom.mats])
    nsf = np.array([m.nu_sig_f for m in geom.mats])
    cdf = np.array([np.cumsum(m.scat, axis=1) / np.where(m.sig_s > 0, m.sig_s, 1.0)[:, None]
                    for m in geom.mats])                       # (M, G, G)
    chi = np.array([m.chi for m in geom.mats])
    return st, ss, nsf, cdf, chi


@dataclass
class MCResult:
    """Per-batch tallies of a Monte Carlo run (active batches only)."""
    k_coll: np.ndarray = None
    k_track: np.ndarray = None
    k_abs: np.ndarray = None
    entropy: np.ndarray = None          # every batch (inactive included)
    k_all: np.ndarray = None            # collision k of every batch
    flux: np.ndarray = None             # (batches, cells, G) track length / W0
    flux_coll: np.ndarray = None        # collision estimator
    leak: np.ndarray = None             # (batches,) right-face leakage / W0
    events: int = 0                     # particle steps (cost proxy)
    collisions: int = 0
    extra: dict = field(default_factory=dict)


def _transport(geom, rng, x, mu, g, w, cell, tabs, k_prev, mode, implicit,
               w_cut, w_surv, imp, tally, sites, n_bins):
    """Transport one batch of particles to death (event-based, vectorized).
    Accumulates into tally (dict of arrays); appends fission sites."""
    st_t, ss_t, nsf_t, cdf_t, chi_t = tabs
    edges = geom.edges
    nmax = geom.n
    cm = geom.cell_mat
    alive = np.ones(len(x), bool)
    while alive.any() or tally["new"]:
        if tally["new"]:                               # split particles join
            xs_, mus_, gs_, ws_, cs_ = (np.concatenate(z) for z in zip(*tally["new"]))
            tally["new"].clear()
            x = np.concatenate([x, xs_]); mu = np.concatenate([mu, mus_])
            g = np.concatenate([g, gs_]); w = np.concatenate([w, ws_])
            cell = np.concatenate([cell, cs_])
            alive = np.concatenate([alive, np.ones(len(xs_), bool)])
        i = np.nonzero(alive)[0]
        if len(i) == 0:
            continue
        tally["events"] += len(i)
        m = cm[cell[i]]
        st = st_t[m, g[i]]
        dcol = -np.log(rng.random(len(i))) / st
        mu_i = mu[i]
        with np.errstate(divide="ignore", invalid="ignore"):
            db = np.where(mu_i > 0, (edges[cell[i] + 1] - x[i]) / mu_i,
                          np.where(mu_i < 0, (edges[cell[i]] - x[i]) / mu_i, np.inf))
        db = np.maximum(db, 0.0)
        hit = db < dcol
        d = np.where(hit, db, dcol)
        if tally.get("active"):
            np.add.at(tally["track"], (cell[i], g[i]), w[i] * d)
            tally["k_track"] += float(np.sum(w[i] * d * nsf_t[m, g[i]]))
        x[i] = x[i] + mu_i * d
        # ---------------------------------------------- boundary crossings
        ih = i[hit]
        if len(ih):
            up = mu[ih] > 0
            newc = cell[ih] + np.where(up, 1, -1)
            x[ih] = np.where(up, edges[cell[ih] + 1], edges[cell[ih]])
            out_r = newc >= nmax
            out_l = newc < 0
            # right face
            jr = ih[out_r]
            if len(jr):
                if geom.right == "reflect":
                    mu[jr] = -mu[jr]
                    newc[out_r] = nmax - 1
                else:
                    if tally.get("active"):
                        tally["leak"] += float(np.sum(w[jr]))
                    alive[jr] = False
            jl = ih[out_l]
            if len(jl):
                if geom.left == "reflect":
                    mu[jl] = -mu[jl]
                    newc[out_l] = 0
                else:
                    alive[jl] = False
            inside = ~(out_r | out_l)
            cell[ih[out_r & (geom.right == "reflect")]] = nmax - 1
            cell[ih[out_l & (geom.left == "reflect")]] = 0
            ji = ih[inside]
            if len(ji):
                oldc = cell[ji]
                cell[ji] = newc[inside]
                if imp is not None:                    # splitting / roulette
                    r = imp[cell[ji]] / imp[oldc]
                    ratio_split = r > 1.0
                    rl = r < 1.0
                    jr2 = ji[rl]
                    if len(jr2):
                        rr = r[rl]
                        keep = rng.random(len(jr2)) < rr
                        w[jr2[keep]] = w[jr2[keep]] / rr[keep]
                        alive[jr2[~keep]] = False
                    js = ji[ratio_split]
                    if len(js):
                        rs = r[ratio_split]
                        nsplit = np.floor(rs + rng.random(len(js))).astype(int)
                        w[js] = w[js] / rs
                        extra = np.repeat(js, np.maximum(nsplit - 1, 0))
                        if len(extra):
                            tally["new"].append((x[extra].copy(), mu[extra].copy(),
                                                 g[extra].copy(), w[extra].copy(),
                                                 cell[extra].copy()))
        # ---------------------------------------------------- collisions
        ic = i[~hit]
        if len(ic) == 0:
            continue
        tally["collisions"] += len(ic)
        mc_ = cm[cell[ic]]
        gc = g[ic]
        stc = st_t[mc_, gc]
        ssc = ss_t[mc_, gc]
        nfc = nsf_t[mc_, gc]
        if tally.get("active"):
            np.add.at(tally["coll"], (cell[ic], gc), w[ic] / stc)
            tally["k_coll"] += float(np.sum(w[ic] * nfc / stc))
        if mode == "k":
            nsite = np.floor(w[ic] * nfc / stc / k_prev + rng.random(len(ic))).astype(int)
            has = nsite > 0
            if has.any():
                xs_ = np.repeat(x[ic][has], nsite[has])
                ms_ = np.repeat(mc_[has], nsite[has])
                sites.append((xs_, ms_))
        if implicit:
            w[ic] = w[ic] * ssc / stc
            scat = np.ones(len(ic), bool)
            low = w[ic] < w_cut
            if low.any():
                jl = ic[low]
                surv = rng.random(len(jl)) < w[jl] / w_surv
                w[jl[surv]] = w_surv
                alive[jl[~surv]] = False
                scat[low] = surv
        else:
            scat = rng.random(len(ic)) * stc < ssc
            ja = ic[~scat]
            if tally.get("active") and len(ja):
                sa = stc[~scat] - ssc[~scat]
                tally["k_abs"] += float(np.sum(w[ja] * nfc[~scat] / sa))
            alive[ja] = False
        js = ic[scat]
        if len(js):
            u = rng.random(len(js))
            row = cdf_t[cm[cell[js]], g[js]]
            g[js] = np.minimum((u[:, None] >= row).sum(axis=1), row.shape[1] - 1)
            mu[js] = 2.0 * rng.random(len(js)) - 1.0
    return


def shannon_entropy(xs: np.ndarray, x_lo: float, x_hi: float, n_bins: int) -> float:
    """Shannon entropy (bits) of the fission-site distribution on n_bins
    equal bins: H = - sum p_i log2 p_i (empty bins contribute 0)."""
    h, _ = np.histogram(xs, bins=n_bins, range=(x_lo, x_hi))
    p = h[h > 0] / h.sum()
    return float(-np.sum(p * np.log2(p)))


def run_k(geom: SlabGeom, n: int, inactive: int, active: int, seed: int,
          implicit: bool = False, w_cut: float = 0.25, w_surv: float = 1.0,
          n_bins: int = 20, start: str = "uniform", k0: float = 1.0) -> MCResult:
    """k-eigenvalue Monte Carlo by source iteration (generations = batches).
    Fission sites are banked at collisions with expected number
    w nuSigma_f/(Sigma_t k_prev); each generation starts n neutrons resampled
    from the bank. start='uniform' (whole slab) or 'left' (first 10 %)."""
    rng = np.random.default_rng(seed)
    tabs = _tables(geom)
    chi_t = tabs[4]
    x_lo, x_hi = geom.edges[0], geom.edges[-1]
    fiss_cells = np.nonzero(np.array([geom.mats[c].nu_sig_f.sum() > 0
                                      for c in geom.cell_mat]))[0]
    lo = geom.edges[fiss_cells[0]]
    hi = geom.edges[fiss_cells[-1] + 1]
    if start == "left":
        hi = lo + 0.1 * (hi - lo)
    bank_x = rng.uniform(lo, hi, n)
    bank_m = geom.cell_mat[np.clip(np.searchsorted(geom.edges, bank_x) - 1, 0, geom.n - 1)]
    res = MCResult()
    kc, kt, ka, ent, kall, fl, flc = [], [], [], [], [], [], []
    k_prev = k0
    events = colls = 0
    for b in range(inactive + active):
        if len(bank_x) == 0:
            raise RuntimeError("fission bank empty")
        pick = rng.choice(len(bank_x), n, replace=len(bank_x) < n)
        x = bank_x[pick].copy()
        msite = bank_m[pick]
        ent.append(shannon_entropy(x, x_lo, x_hi, n_bins))
        cell = np.clip(np.searchsorted(geom.edges, x, side="right") - 1, 0, geom.n - 1)
        chi_c = np.cumsum(chi_t[msite], axis=1)
        g = np.minimum((rng.random(n)[:, None] >= chi_c).sum(axis=1), geom.G - 1)
        mu = 2.0 * rng.random(n) - 1.0
        w = np.ones(n)
        act = b >= inactive
        tally = {"active": True, "track": np.zeros((geom.n, geom.G)),
                 "coll": np.zeros((geom.n, geom.G)), "k_track": 0.0, "k_coll": 0.0,
                 "k_abs": 0.0, "leak": 0.0, "events": 0, "collisions": 0, "new": []}
        sites = []
        _transport(geom, rng, x, mu, g, w, cell, tabs, k_prev, "k", implicit,
                   w_cut, w_surv, None, tally, sites, n_bins)
        events += tally["events"]
        colls += tally["collisions"]
        k_gen = tally["k_coll"] / n
        kall.append(k_gen)
        if act:
            kc.append(k_gen)
            kt.append(tally["k_track"] / n)
            ka.append(tally["k_abs"] / n if not implicit else np.nan)
            fl.append(tally["track"] / n / geom.widths()[:, None])
            flc.append(tally["coll"] / n / geom.widths()[:, None])
        bank_x = np.concatenate([s[0] for s in sites]) if sites else np.array([])
        bank_m = np.concatenate([s[1] for s in sites]) if sites else np.array([], int)
        k_prev = k_gen
    res.k_coll, res.k_track, res.k_abs = np.array(kc), np.array(kt), np.array(ka)
    res.entropy, res.k_all = np.array(ent), np.array(kall)
    res.flux, res.flux_coll = np.array(fl), np.array(flc)
    res.events, res.collisions = events, colls
    return res


def run_k_delta(geom: SlabGeom, n: int, inactive: int, active: int, seed: int,
                k0: float = 1.0, n_bins: int = 20) -> MCResult:
    """k-eigenvalue Monte Carlo with Woodcock delta tracking in a reflective
    cell (both faces reflecting). Every tentative collision point scores the
    collision estimator w/Sigma_maj of the flux; real collisions are accepted
    with probability Sigma_t(x)/Sigma_maj; analog capture."""
    rng = np.random.default_rng(seed)
    st_t, ss_t, nsf_t, cdf_t, chi_t = _tables(geom)
    smaj = st_t.max(axis=0)                                    # (G,)
    L = geom.edges[-1]
    h = geom.widths()
    fiss_cells = np.nonzero(np.array([geom.mats[c].nu_sig_f.sum() > 0
                                      for c in geom.cell_mat]))[0]
    lo, hi = geom.edges[fiss_cells[0]], geom.edges[fiss_cells[-1] + 1]
    bank_x = rng.uniform(lo, hi, n)
    bank_m = geom.cell_mat[np.clip(np.searchsorted(geom.edges, bank_x, side="right") - 1, 0, geom.n - 1)]
    res = MCResult()
    kc, ent, kall, fl = [], [], [], []
    k_prev = k0
    events = colls = 0
    for b in range(inactive + active):
        pick = rng.choice(len(bank_x), n, replace=len(bank_x) < n)
        x = bank_x[pick].copy()
        msite = bank_m[pick]
        ent.append(shannon_entropy(x, 0.0, L, n_bins))
        chi_c = np.cumsum(chi_t[msite], axis=1)
        g = np.minimum((rng.random(n)[:, None] >= chi_c).sum(axis=1), geom.G - 1)
        mu = 2.0 * rng.random(n) - 1.0
        w = np.ones(n)
        alive = np.ones(n, bool)
        coll = np.zeros((geom.n, geom.G))
        kcol = 0.0
        sites = []
        while alive.any():
            i = np.nonzero(alive)[0]
            events += len(i)
            d = -np.log(rng.random(len(i))) / smaj[g[i]]
            xn = x[i] + mu[i] * d
            y = np.mod(xn, 2.0 * L)
            back = y > L
            x[i] = np.where(back, 2.0 * L - y, y)
            # the image path runs backwards after an odd number of mirrors
            mu[i] = np.where(back, -mu[i], mu[i])
            cell = np.clip(np.searchsorted(geom.edges, x[i], side="right") - 1, 0, geom.n - 1)
            m = geom.cell_mat[cell]
            st = st_t[m, g[i]]
            np.add.at(coll, (cell, g[i]), w[i] / smaj[g[i]])
            real = rng.random(len(i)) * smaj[g[i]] < st
            ic = i[real]
            if len(ic) == 0:
                continue
            colls += len(ic)
            mc_ = m[real]; gc = g[ic]; stc = st[real]
            ssc = ss_t[mc_, gc]; nfc = nsf_t[mc_, gc]
            kcol += float(np.sum(w[ic] * nfc / stc))
            nsite = np.floor(w[ic] * nfc / stc / k_prev + rng.random(len(ic))).astype(int)
            has = nsite > 0
            if has.any():
                sites.append((np.repeat(x[ic][has], nsite[has]), np.repeat(mc_[has], nsite[has])))
            scat = rng.random(len(ic)) * stc < ssc
            alive[ic[~scat]] = False
            js = ic[scat]
            if len(js):
                row = cdf_t[mc_[scat], g[js]]
                g[js] = np.minimum((rng.random(len(js))[:, None] >= row).sum(axis=1), geom.G - 1)
                mu[js] = 2.0 * rng.random(len(js)) - 1.0
        k_gen = kcol / n
        kall.append(k_gen)
        if b >= inactive:
            kc.append(k_gen)
            fl.append(coll / n / h[:, None])
        bank_x = np.concatenate([s[0] for s in sites])
        bank_m = np.concatenate([s[1] for s in sites])
        k_prev = k_gen
    res.k_coll, res.k_all, res.entropy = np.array(kc), np.array(kall), np.array(ent)
    res.flux_coll = np.array(fl)
    res.events, res.collisions = events, colls
    return res


def run_fixed(geom: SlabGeom, n: int, batches: int, seed: int, source,
              implicit: bool = False, w_cut: float = 0.25, w_surv: float = 1.0,
              importance=None) -> MCResult:
    """Fixed-source Monte Carlo (no fission). source(rng, n) -> (x, mu, g).
    importance: per-cell importances for geometric splitting/roulette."""
    rng = np.random.default_rng(seed)
    tabs = _tables(geom)
    imp = None if importance is None else np.asarray(importance, float)
    res = MCResult()
    fl, flc, lk = [], [], []
    events = colls = 0
    for b in range(batches):
        x, mu, g = source(rng, n)
        x = np.asarray(x, float).copy()
        mu = np.asarray(mu, float).copy()
        g = np.asarray(g, int).copy()
        w = np.ones(n)
        cell = np.clip(np.searchsorted(geom.edges, x, side="right") - 1, 0, geom.n - 1)
        tally = {"active": True, "track": np.zeros((geom.n, geom.G)),
                 "coll": np.zeros((geom.n, geom.G)), "k_track": 0.0, "k_coll": 0.0,
                 "k_abs": 0.0, "leak": 0.0, "events": 0, "collisions": 0, "new": []}
        _transport(geom, rng, x, mu, g, w, cell, tabs, 1.0, "fixed", implicit,
                   w_cut, w_surv, imp, tally, [], 0)
        events += tally["events"]
        colls += tally["collisions"]
        fl.append(tally["track"] / n / geom.widths()[:, None])
        flc.append(tally["coll"] / n / geom.widths()[:, None])
        lk.append(tally["leak"] / n)
    res.flux, res.leak, res.flux_coll = np.array(fl), np.array(lk), np.array(flc)
    res.events, res.collisions = events, colls
    return res


def batch_mean(v) -> tuple[float, float]:
    """Mean and standard deviation of the mean of batch values."""
    v = np.asarray(v, float)
    return float(v.mean()), float(v.std(ddof=1) / math.sqrt(len(v)))


def fom(rel_err: float, cost: float) -> float:
    """Figure of merit 1/(R^2 T) with T any cost measure (here: events)."""
    return 1.0 / (rel_err ** 2 * cost)


# ================================================ 6. slab method of characteristics

def gauss_half(n: int):
    """Gauss-Legendre points and weights on (0, 1) (double-Gauss half range);
    the weights sum to 1."""
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


def segment(psi_in, q_over_st, tau):
    """Step characteristic across one segment of optical length tau with a
    flat source: outgoing and segment-average angular flux."""
    e = np.exp(-tau)
    out = psi_in * e + q_over_st * (1.0 - e)
    with np.errstate(invalid="ignore", divide="ignore"):
        avg = np.where(tau > 1e-10, q_over_st + (psi_in - out) / tau,
                       0.5 * (psi_in + out))
    return out, avg


def moc_slab(geom: SlabGeom, n_mu: int = 8, tol: float = 1e-9,
             max_outer: int = 2000, inner: int = 4) -> dict:
    """Multigroup slab MOC (step characteristic, isotropic scattering,
    double-Gauss angles) k-eigenvalue by power iteration. Boundaries
    'reflect' or 'vacuum'. Returns k, scalar flux (cells x G), iterations."""
    mu, wq = gauss_half(n_mu)
    h = geom.widths()
    M = geom.cell_mat
    st = np.array([geom.mats[m].sig_t for m in M])           # (N, G)
    sc = np.array([geom.mats[m].scat for m in M])             # (N, G, G)
    nsf = np.array([geom.mats[m].nu_sig_f for m in M])
    chi = np.array([geom.mats[m].chi for m in M])
    N, G = st.shape
    phi = np.ones((N, G))
    psiL = np.zeros((G, n_mu))     # incoming at left face (mu > 0)
    psiR = np.zeros((G, n_mu))     # incoming at right face (mu < 0)
    k = 1.0
    F = np.sum(nsf * phi, axis=1)
    hist = []
    for it in range(1, max_outer + 1):
        phi_old = phi.copy()
        for g in range(G):
            for _ in range(inner):
                q = np.einsum("nh,nh->n", sc[:, :, g], phi) + chi[:, g] * F / k
                qs = 0.5 * q / st[:, g]                 # per unit mu
                newphi = np.zeros(N)
                # mu > 0 sweep (left -> right)
                p = psiL[g].copy()
                outR = None
                for c in range(N):
                    tau = st[c, g] * h[c] / mu
                    p, avg = segment(p, qs[c], tau)
                    newphi[c] += np.dot(wq, avg)
                outR = p
                # mu < 0 sweep (right -> left)
                p = outR.copy() if geom.right == "reflect" else np.zeros(n_mu)
                for c in range(N - 1, -1, -1):
                    tau = st[c, g] * h[c] / mu
                    p, avg = segment(p, qs[c], tau)
                    newphi[c] += np.dot(wq, avg)
                psiL[g] = p.copy() if geom.left == "reflect" else np.zeros(n_mu)
                phi[:, g] = newphi
        Fn = np.sum(nsf * phi, axis=1)
        k_new = k * np.sum(Fn * h) / np.sum(F * h)
        dk = abs(k_new - k)
        dphi = np.max(np.abs(phi - phi_old)) / np.max(np.abs(phi))
        F, k = Fn, k_new
        hist.append(k)
        if dk < tol and dphi < tol * 10:
            break
    return {"k": k, "phi": phi, "iterations": it, "history": hist}


# ================================================= 7. analytic nodal method

def _gfun(lam: complex, h: float):
    """Half-node coefficients g_a, g_b (1/cm) of a mode with phi'' = -lam phi
    in a node of width h: -phi'(h/2) = g_a phibar - g_b phi_s."""
    lam = complex(lam)
    B = np.sqrt(lam)
    th = B * h / 2.0
    if abs(th) < 1e-5:
        ga = 2.0 / h * (1.0 + th * th / 3.0)
        gb = 2.0 / h * (1.0 - th * th / 3.0)   # th cot th ~ 1 - th^2/3
        return ga, gb
    s = np.sin(th)
    return B * th / (s * s), B * np.cos(th) / s


def half_node_matrices(D, Sig, F, k: float, h: float):
    """Two-group (or G-group) half-node relation J_R = A phibar - Bm phi_s
    for a homogeneous node: phi'' = -M phi, M = D^-1 (F/k - Sig)."""
    Dm = np.diag(D)
    Mm = np.linalg.solve(Dm, F / k - Sig)
    lam, V = np.linalg.eig(Mm)
    Vi = np.linalg.inv(V)
    ga = np.array([_gfun(l, h)[0] for l in lam])
    gb = np.array([_gfun(l, h)[1] for l in lam])
    A = (Dm @ V @ np.diag(ga) @ Vi).real
    Bm = (Dm @ V @ np.diag(gb) @ Vi).real
    return A, Bm, lam


@dataclass
class Node:
    """One homogeneous node: width h (cm), group constants as matrices.
    Sig = removal/transfer matrix (diag Sigma_a + out-scatter, off-diagonal
    -Sigma_{h->g}), F = chi nuSigma_f^T, discontinuity factors f_L, f_R per
    group (1 = continuous flux)."""
    h: float
    D: np.ndarray
    Sig: np.ndarray
    F: np.ndarray
    fL: np.ndarray = None
    fR: np.ndarray = None

    def __post_init__(self):
        G = len(self.D)
        if self.fL is None:
            self.fL = np.ones(G)
        if self.fR is None:
            self.fR = np.ones(G)


def node_from_2g(h, D1, D2, Sa1, Sa2, S12, nSf1=0.0, nSf2=0.0, fL=None, fR=None) -> Node:
    Sig = np.array([[Sa1 + S12, 0.0], [-S12, Sa2]])
    F = np.array([[nSf1, nSf2], [0.0, 0.0]])
    return Node(h, np.array([D1, D2]), Sig, F,
                None if fL is None else np.asarray(fL, float),
                None if fR is None else np.asarray(fR, float))


def nodal_solve(nodes: list[Node], left: str = "reflect", right: str = "zero",
                tol: float = 1e-10, max_iter: int = 500, k0: float = 1.0) -> dict:
    """Analytic nodal method in 1-D: unknowns are node-average fluxes; face
    currents come from matching the half-node relations of the two
    neighbours (continuity of f*phi_s and of J). Power iteration on k with
    the k-dependent coupling recomputed every outer iteration."""
    N = len(nodes)
    G = len(nodes[0].D)
    k = k0
    phib = np.ones(N * G)
    hist = []
    for it in range(1, max_iter + 1):
        AB = [half_node_matrices(nd.D, nd.Sig, nd.F, k, nd.h) for nd in nodes]
        L = np.zeros((N * G, N * G))
        Fm = np.zeros((N * G, N * G))
        sl = [slice(i * G, (i + 1) * G) for i in range(N)]

        def face_current(i):
            """Matrices (Ci, Cj) with J at the face between i and i+1 =
            Ci phibar_i + Cj phibar_{i+1}; (positive to +x)."""
            Ai, Bi = AB[i][0], AB[i][1]
            Aj, Bj = AB[i + 1][0], AB[i + 1][1]
            fi = np.diag(1.0 / nodes[i].fR)
            fj = np.diag(1.0 / nodes[i + 1].fL)
            # node i: J = Ai pb_i - Bi fi phi*;  node j: J = -(Aj pb_j - Bj fj phi*)
            S = Bi @ fi + Bj @ fj
            Sinv = np.linalg.inv(S)
            # phi* = Sinv (Ai pb_i + Aj pb_j)
            Ci = Ai - Bi @ fi @ Sinv @ Ai
            Cj = -Bi @ fi @ Sinv @ Aj
            return Ci, Cj

        for i, nd in enumerate(nodes):
            L[sl[i], sl[i]] += nd.Sig * nd.h
            Fm[sl[i], sl[i]] += nd.F * nd.h
        for i in range(N - 1):
            Ci, Cj = face_current(i)
            # J leaves node i (+) and enters node i+1 (-)
            L[sl[i], sl[i]] += Ci
            L[sl[i], sl[i + 1]] += Cj
            L[sl[i + 1], sl[i]] -= Ci
            L[sl[i + 1], sl[i + 1]] -= Cj
        # outer faces
        A0 = AB[0][0]
        An = AB[-1][0]
        if left == "zero":
            L[sl[0], sl[0]] += A0           # J_left (into -x) = A0 pb
        if right == "zero":
            L[sl[-1], sl[-1]] += An
        src = Fm @ phib
        new = np.linalg.solve(L, src / k)
        k_new = k * np.sum(Fm @ new) / np.sum(src)
        phib = new / np.max(np.abs(new))
        hist.append(k_new)
        if abs(k_new - k) < tol:
            k = k_new
            break
        k = k_new
    return {"k": k, "phibar": phib.reshape(N, G), "iterations": it, "history": hist}


def node_power(res: dict, nodes: list[Node]) -> np.ndarray:
    """nuSigma_f phibar h per node, normalised to mean 1 over fuel nodes."""
    p = np.array([np.sum(nd.F[0] * res["phibar"][i]) * nd.h for i, nd in enumerate(nodes)])
    fuel = p > 0
    return p / p[fuel].mean()


# ======================================================== 8. depletion coupling

def depl_exact(n0: float, c: float, t: float) -> float:
    """One fissile nuclide at constant power: dN/dt = -c (atoms/s),
    c = (sigma_a/sigma_f) * fission rate: N(t) = N0 - c t."""
    return n0 - c * t


def depl_bos(n0: float, c: float, t_end: float, steps: int) -> float:
    """Beginning-of-step flux held over each step: the flux is renormalised
    to the power at the start of the step (rate c/N_n per atom), then
    N_{n+1} = N_n exp(-(c/N_n) dt)."""
    n = n0
    dt = t_end / steps
    for _ in range(steps):
        n = n * math.exp(-(c / n) * dt)
    return n


def depl_pc(n0: float, c: float, t_end: float, steps: int) -> float:
    """Predictor-corrector (CE/LI-like with the average rate): predictor as
    BOS; the flux is recomputed at the predicted end state; the corrector
    uses the mean of the start and end reaction rates per atom."""
    n = n0
    dt = t_end / steps
    for _ in range(steps):
        r0 = c / n
        n_p = n * math.exp(-r0 * dt)
        r1 = c / n_p
        n = n * math.exp(-0.5 * (r0 + r1) * dt)
    return n


# ============================================= 9. verification, statistics

def fd_dirichlet(a: float, n: int, D: float, sa: float, src, bug: bool = False):
    """Vertex-centred finite differences for -D phi'' + sa phi = S(x) on
    [0, a], phi(0) = phi(a) = 0, n intervals. bug=True replaces the second
    difference by a deliberately wrong one at the first interior node (a
    planted mistake for the verification lesson)."""
    h = a / n
    x = np.linspace(0.0, a, n + 1)
    m = n - 1
    main = np.full(m, 2.0 * D / h ** 2 + sa)
    off = np.full(m - 1, -D / h ** 2)
    A = np.diag(main) + np.diag(off, 1) + np.diag(off, -1)
    b = src(x[1:-1]).astype(float)
    if bug:
        A[0, 0] = 1.0 * D / h ** 2 + sa           # wrong first-row coefficient
    phi = np.zeros(n + 1)
    phi[1:-1] = np.linalg.solve(A, b)
    return x, phi


def observed_order(e1: float, e2: float, ratio: float = 2.0) -> float:
    """p = ln(e1/e2)/ln(r) for errors at meshes h and h/r."""
    return math.log(e1 / e2) / math.log(ratio)


def ce_stats(c, e, sc, se):
    """C/E statistics of a set of benchmarks: values r_i = C/E, combined
    uncertainties u_i (independent), the plain mean and its standard error,
    the weighted mean (weights 1/u^2) and its uncertainty, chi^2/dof."""
    c, e, sc, se = (np.asarray(v, float) for v in (c, e, sc, se))
    r = c / e
    u = r * np.sqrt((sc / c) ** 2 + (se / e) ** 2)
    n = len(r)
    mean = float(r.mean())
    s = float(r.std(ddof=1))
    w = 1.0 / u ** 2
    wm = float(np.sum(w * r) / np.sum(w))
    wu = float(1.0 / math.sqrt(np.sum(w)))
    chi2 = float(np.sum(((r - wm) / u) ** 2) / (n - 1))
    return {"r": r, "u": u, "n": n, "mean": mean, "sd": s,
            "se": s / math.sqrt(n), "wmean": wm, "wunc": wu, "chi2_dof": chi2}
