"""Chapter 10 model: two-group diffusion theory, reflectors and flux traps.

Pure functions (no file output). Units: cm, 1/cm; fluxes are relative.

  * Mat: two-group constants of one region (fast group 1, thermal group 2).
  * infinite medium and bare reactor: k_inf, k(B^2), the two buckling roots.
  * one-group and modified one-group comparisons, reflector savings.
  * analytic two-group reflected slab (criticality determinant, flux shapes).
  * 1-D finite-volume solver (slab or cylinder, several regions, axial
    leakage as D B_z^2) with power iteration.
  * flux-trap metrics from a solution.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, replace

import numpy as np
from scipy.linalg import solve_banded
from scipy.optimize import brentq

J0_ZERO = 2.404825557695773       # first zero of the Bessel function J0


# ----------------------------------------------------------------- constants

@dataclass(frozen=True)
class Mat:
    """Two-group constants: D in cm, cross sections in 1/cm."""
    name: str
    D1: float
    D2: float
    Sa1: float
    Sa2: float
    S12: float
    nSf1: float = 0.0
    nSf2: float = 0.0

    @property
    def Sr1(self) -> float:
        """Fast removal: absorption plus down-scatter, Sigma_R1."""
        return self.Sa1 + self.S12


def fuel(name: str, row: list[float]) -> Mat:
    """Fuel from a register row [D1, D2, Sa1, Sa2, nuSf1, nuSf2, S12, kinf]."""
    d1, d2, a1, a2, f1, f2, s12 = row[:7]
    return Mat(name, d1, d2, a1, a2, s12, f1, f2)


def nonfuel(name: str, row: list[float]) -> Mat:
    """Reflector from a register row [D1, D2, Sa1, Sa2, S12]."""
    d1, d2, a1, a2, s12 = row
    return Mat(name, d1, d2, a1, a2, s12)


def with_transverse(m: Mat, b2: float) -> Mat:
    """Transverse leakage D_g B^2 added to each group's absorption, so a 1-D
    model can stand for a core of finite height (eq-ch10-transverse)."""
    return replace(m, Sa1=m.Sa1 + m.D1 * b2, Sa2=m.Sa2 + m.D2 * b2)


def with_extra_absorption(m: Mat, dsa2: float, name: str | None = None) -> Mat:
    """The same region with an added thermal absorption (a homogenized
    target)."""
    return replace(m, Sa2=m.Sa2 + dsa2, name=name or m.name)


def collapse_infinite(sa: list[float], scatter: list[list[float]],
                      source: list[float], n_fast: int) -> dict:
    """Collapse multigroup data of a NON-multiplying medium to two groups
    with its own infinite-medium spectrum for a given source
    (eq-ch10-collapse).
    sa: absorption per group; scatter: [from, to, value] (1-based);
    groups 1..n_fast form the fast group. Returns the group fluxes and the
    two-group Sa1, Sa2 and net S12 (down-scatter minus up-scatter)."""
    g = len(sa)
    a = np.zeros((g, g))
    for i in range(g):
        a[i, i] = sa[i]
    for fr, to, v in scatter:
        a[fr - 1, fr - 1] += v
        a[to - 1, fr - 1] -= v
    phi = np.linalg.solve(a, np.array(source, dtype=float))
    fast, th = phi[:n_fast], phi[n_fast:]
    down = sum(v * phi[fr - 1] for fr, to, v in scatter if fr <= n_fast < to)
    up = sum(v * phi[fr - 1] for fr, to, v in scatter if to <= n_fast < fr)
    return {"phi": phi / phi.sum(),
            "Sa1": float(np.dot(sa[:n_fast], fast) / fast.sum()),
            "Sa2": float(np.dot(sa[n_fast:], th) / th.sum()),
            "S12": float((down - up) / fast.sum())}


# ----------------------------------------------------------- infinite / bare

def kinf(m: Mat) -> float:
    """k_inf = (nuSf1 + nuSf2 S12/Sa2) / Sigma_R1 (eq-ch10-kinf)."""
    return (m.nSf1 + m.nSf2 * m.S12 / m.Sa2) / m.Sr1


def spectral_ratio_inf(m: Mat) -> float:
    """phi2/phi1 in an infinite medium: S12/Sa2."""
    return m.S12 / m.Sa2


def lengths(m: Mat) -> tuple[float, float, float]:
    """(L1^2, L2^2, M^2) in cm^2: D1/Sigma_R1, D2/Sa2 and their sum."""
    l1 = m.D1 / m.Sr1
    l2 = m.D2 / m.Sa2
    return l1, l2, l1 + l2


def k_bare(m: Mat, b2: float) -> float:
    """Two-group k of a bare homogeneous reactor of buckling B^2
    (eq-ch10-kbare)."""
    a = m.Sr1 + m.D1 * b2
    t = m.Sa2 + m.D2 * b2
    return m.nSf1 / a + m.nSf2 * m.S12 / (a * t)


def k_modified_one_group(m: Mat, b2: float) -> float:
    """k = k_inf / (1 + M^2 B^2)."""
    return kinf(m) / (1.0 + lengths(m)[2] * b2)


def k_one_group_product(m: Mat, b2: float) -> float:
    """k = k_inf / ((1 + L1^2 B^2)(1 + L2^2 B^2)), the two-group form when the
    fast fission is folded into k_inf (exact only for nuSf1 = 0)."""
    l1, l2, _ = lengths(m)
    return kinf(m) / ((1 + l1 * b2) * (1 + l2 * b2))


def bucklings(m: Mat, k: float = 1.0) -> tuple[float, float]:
    """The two roots of the two-group characteristic equation for a given k:
    returns (mu2, nu2) with B^2 = mu2 > 0 (oscillating) and B^2 = -nu2 < 0
    (exponential). Requires k < k_inf for mu2 > 0 (eq-ch10-roots)."""
    f1, f2 = m.nSf1 / k, m.nSf2 / k
    a = m.D1 * m.D2
    b = m.D1 * m.Sa2 + m.D2 * (m.Sr1 - f1)
    c = (m.Sr1 - f1) * m.Sa2 - f2 * m.S12
    disc = math.sqrt(b * b - 4 * a * c)
    r_plus = (-b + disc) / (2 * a)
    r_minus = (-b - disc) / (2 * a)
    return r_plus, -r_minus


def critical_buckling(m: Mat) -> float:
    return bucklings(m, 1.0)[0]


def coupling(m: Mat, b2: float) -> float:
    """phi2/phi1 of a spatial mode with Laplacian -B^2: S12/(Sa2 + D2 B^2)."""
    return m.S12 / (m.Sa2 + m.D2 * b2)


def bare_sizes(b2: float) -> dict[str, float]:
    """Critical sizes (zero flux at the surface) for buckling B^2:
    slab thickness, sphere radius, and the radius of a cylinder whose height
    equals its diameter (B^2 = (j0/R)^2 + (pi/2R)^2)."""
    b = math.sqrt(b2)
    return {"slab": math.pi / b,
            "sphere": math.pi / b,
            "cyl_h_eq_d": math.sqrt(J0_ZERO ** 2 + (math.pi / 2) ** 2) / b}


def cylinder_radius(b2: float, height: float) -> float:
    """Radius of a bare cylinder of given (extrapolated) height that has
    total buckling B^2; nan if the height alone exceeds it."""
    br2 = b2 - (math.pi / height) ** 2
    return J0_ZERO / math.sqrt(br2) if br2 > 0 else float("nan")


def cylinder_buckling(radius: float, height: float) -> float:
    return (J0_ZERO / radius) ** 2 + (math.pi / height) ** 2


def chopped_cosine_avg(height: float, height_ext: float) -> float:
    """Axial average of cos(pi z / H_ext) over |z| < H/2 (peak = 1)."""
    x = math.pi * height / (2 * height_ext)
    return math.sin(x) / x


# ------------------------------------------------------- one-group reflector

def one_group_savings(dc: float, dr: float, lr: float, b: float,
                      thickness: float) -> float:
    """Exact one-group reflector savings of a slab (eq-ch10-delta1):
    delta = (1/B) arctan[(Dc/Dr) B Lr tanh(T/Lr)]; T = inf allowed."""
    th = 1.0 if math.isinf(thickness) else math.tanh(thickness / lr)
    return math.atan(dc / dr * b * lr * th) / b


def one_group_savings_small(dc: float, dr: float, lr: float,
                            thickness: float) -> float:
    """Small-B limit: delta ~ (Dc/Dr) Lr tanh(T/Lr)."""
    th = 1.0 if math.isinf(thickness) else math.tanh(thickness / lr)
    return dc / dr * lr * th


# ------------------------------------------------------------ reflected slab

def reflector_params(r: Mat) -> tuple[float, float, float]:
    """(kappa1, kappa2, s_r): decay constants of the reflector fast and
    thermal modes and the thermal-to-fast amplitude of the fast mode,
    s_r = S12 / (D2 (kappa2^2 - kappa1^2)) (eq-ch10-refl)."""
    k1 = math.sqrt(r.Sr1 / r.D1)
    k2 = math.sqrt(r.Sa2 / r.D2)
    sr = r.S12 / (r.D2 * (k2 * k2 - k1 * k1))
    return k1, k2, sr


def _th(x: float) -> float:
    return 1.0 if math.isinf(x) else math.tanh(x)


def slab_matrix(c: Mat, r: Mat, a: float, t: float,
                k: float = 1.0) -> np.ndarray:
    """4x4 interface matrix of a symmetric slab core (half-thickness a)
    with a reflector of thickness t (inf allowed) on each side. Unknowns
    [A, C, F, G]: core phi1 = A cos(mu x) + C cosh(nu x)/cosh(nu a); reflector
    fast amplitude F and thermal amplitude G (eq-ch10-det)."""
    mu2, nu2 = bucklings(c, k)
    mu, nu = math.sqrt(mu2), math.sqrt(nu2)
    s_mu = coupling(c, mu2)
    s_nu = coupling(c, -nu2)
    k1, k2, sr = reflector_params(r)
    t1, t2 = _th(k1 * t), _th(k2 * t)
    cm, sm = math.cos(mu * a), math.sin(mu * a)
    tn = math.tanh(nu * a)
    return np.array([
        [cm, 1.0, -t1, 0.0],
        [s_mu * cm, s_nu, -sr * t1, -t2],
        [c.D1 * mu * sm, -c.D1 * nu * tn, -r.D1 * k1, 0.0],
        [c.D2 * s_mu * mu * sm, -c.D2 * s_nu * nu * tn, -r.D2 * sr * k1,
         -r.D2 * k2],
    ])


def slab_det(c: Mat, r: Mat, a: float, t: float, k: float = 1.0) -> float:
    return float(np.linalg.det(slab_matrix(c, r, a, t, k)))


def slab_critical_halfwidth(c: Mat, r: Mat, t: float) -> float:
    """Critical half-thickness a of the reflected slab at k = 1: the root of
    the determinant with mu a in (0, pi/2)."""
    mu = math.sqrt(bucklings(c, 1.0)[0])
    hi = math.pi / (2 * mu) * (1 - 1e-12)
    return brentq(lambda a: slab_det(c, r, a, t, 1.0), 1e-6, hi, xtol=1e-12)


def slab_k(c: Mat, r: Mat, a: float, t: float) -> float:
    """k-eigenvalue of a reflected slab of half-thickness a: the largest k
    (fundamental mode) at which the determinant vanishes."""
    kmax = kinf(c) * (1 - 1e-9)
    ks = np.linspace(kmax, 0.3, 600)
    vals = [slab_det(c, r, a, t, kk) for kk in ks]
    for i in range(len(ks) - 1):
        if vals[i] == 0.0:
            return float(ks[i])
        if vals[i] * vals[i + 1] < 0:
            return brentq(lambda kk: slab_det(c, r, a, t, kk),
                          ks[i + 1], ks[i], xtol=1e-13)
    raise ValueError("no root found")


def slab_savings_two_group(c: Mat, r: Mat, t: float) -> float:
    """Two-group reflector savings: bare critical half-thickness minus the
    reflected one (both at k = 1, zero flux at the outer surface)."""
    a_bare = math.pi / (2 * math.sqrt(critical_buckling(c)))
    return a_bare - slab_critical_halfwidth(c, r, t)


def slab_fluxes(c: Mat, r: Mat, a: float, t: float, x: np.ndarray,
                k: float = 1.0) -> tuple[np.ndarray, np.ndarray]:
    """Analytic flux shapes of the reflected slab at eigenvalue k (normalised
    to phi1(0) = 1). x from 0 to a + t (finite t) or any x for t = inf."""
    mtx = slab_matrix(c, r, a, t, k)
    _, _, vt = np.linalg.svd(mtx)
    A, C, F, G = vt[-1]
    mu2, nu2 = bucklings(c, k)
    mu, nu = math.sqrt(mu2), math.sqrt(nu2)
    s_mu, s_nu = coupling(c, mu2), coupling(c, -nu2)
    k1, k2, sr = reflector_params(r)
    p1 = np.empty_like(x, dtype=float)
    p2 = np.empty_like(x, dtype=float)
    core = x <= a
    xc = x[core]
    ch = np.cosh(nu * xc) / math.cosh(nu * a)
    p1[core] = A * np.cos(mu * xc) + C * ch
    p2[core] = A * s_mu * np.cos(mu * xc) + C * s_nu * ch
    xr = x[~core]
    if math.isinf(t):
        e1, e2 = np.exp(-k1 * (xr - a)), np.exp(-k2 * (xr - a))
    else:
        e1 = np.sinh(k1 * (a + t - xr)) / math.cosh(k1 * t)
        e2 = np.sinh(k2 * (a + t - xr)) / math.cosh(k2 * t)
    p1[~core] = F * e1
    p2[~core] = G * e2 + F * sr * e1
    norm = p1[0] if x[0] == 0 else A + C / math.cosh(nu * a)
    return p1 / norm, p2 / norm


# ---------------------------------------------------------------- 1-D solver

@dataclass
class Solution:
    """Result of fd_solve: cell centres, edges, volumes, region index per
    cell, fluxes, fission source and the eigenvalue."""
    x: np.ndarray
    edges: np.ndarray
    vol: np.ndarray
    region: np.ndarray
    phi1: np.ndarray
    phi2: np.ndarray
    k: float
    iterations: int
    mats: list
    k_history: list

    def source(self) -> np.ndarray:
        """nu Sigma_f phi per cell (proportional to the power density when nu
        is the same in both groups)."""
        f1 = np.array([self.mats[i].nSf1 for i in self.region])
        f2 = np.array([self.mats[i].nSf2 for i in self.region])
        return f1 * self.phi1 + f2 * self.phi2

    def total_source(self) -> float:
        return float(np.sum(self.source() * self.vol))

    def average(self, phi: np.ndarray, mask: np.ndarray) -> float:
        v = self.vol[mask]
        return float(np.sum(phi[mask] * v) / np.sum(v))


def _mesh(regions: list[tuple[Mat, float]], h: float):
    edges = [0.0]
    reg = []
    for i, (_, width) in enumerate(regions):
        n = max(1, int(round(width / h)))
        start = edges[-1]
        edges += list(start + width * np.arange(1, n + 1) / n)
        reg += [i] * n
    edges = np.array(edges)
    return edges, np.array(reg)


def _operator(d: np.ndarray, rem: np.ndarray, edges: np.ndarray, geom: str,
              outer: str) -> tuple[np.ndarray, np.ndarray]:
    """Banded (tridiagonal) diffusion operator -div(D grad) + removal, cell
    centred, integrated over cell volumes; symmetry (zero current) at x = 0;
    outer boundary 'zero' (phi = 0 at the surface) or 'reflective'."""
    n = len(d)
    w = np.diff(edges)
    if geom == "slab":
        area = np.ones(n + 1)
        vol = w.copy()
    elif geom == "cyl":
        area = 2 * math.pi * edges
        vol = math.pi * (edges[1:] ** 2 - edges[:-1] ** 2)
    else:
        raise ValueError(geom)
    coup = np.zeros(n + 1)      # coupling coefficient at each edge
    for i in range(1, n):
        coup[i] = area[i] / (w[i - 1] / (2 * d[i - 1]) + w[i] / (2 * d[i]))
    coup[0] = 0.0
    coup[n] = area[n] * 2 * d[-1] / w[-1] if outer == "zero" else 0.0
    ab = np.zeros((3, n))
    diag = rem * vol + coup[:-1] + coup[1:]
    ab[1] = diag
    ab[0, 1:] = -coup[1:n]
    ab[2, :-1] = -coup[1:n]
    return ab, vol


def fd_solve(regions: list[tuple[Mat, float]], geom: str = "slab",
             h: float = 0.1, bz2: float = 0.0, outer: str = "zero",
             tol: float = 1e-9, max_iter: int = 20000) -> Solution:
    """Two-group 1-D finite-volume diffusion with power iteration
    (eq-ch10-power). regions: [(Mat, width), ...] from the centre outward."""
    mats = [m for m, _ in regions]
    edges, reg = _mesh(regions, h)
    m_of = [mats[i] for i in reg]
    d1 = np.array([m.D1 for m in m_of])
    d2 = np.array([m.D2 for m in m_of])
    r1 = np.array([m.Sr1 + m.D1 * bz2 for m in m_of])
    r2 = np.array([m.Sa2 + m.D2 * bz2 for m in m_of])
    s12 = np.array([m.S12 for m in m_of])
    f1 = np.array([m.nSf1 for m in m_of])
    f2 = np.array([m.nSf2 for m in m_of])
    a1, vol = _operator(d1, r1, edges, geom, outer)
    a2, _ = _operator(d2, r2, edges, geom, outer)
    # [start: sweep]
    phi1 = np.ones(len(reg))
    phi2 = np.ones(len(reg))
    src = (f1 * phi1 + f2 * phi2) * vol
    k = 1.0
    hist = [k]
    for it in range(1, max_iter + 1):
        phi1 = solve_banded((1, 1), a1, src / k)
        phi2 = solve_banded((1, 1), a2, s12 * phi1 * vol)
        new = (f1 * phi1 + f2 * phi2) * vol
        k_new = k * new.sum() / src.sum()
        shape = np.max(np.abs(new / new.sum() - src / src.sum()))
        conv = abs(k_new - k) < tol and shape < tol
        src, k = new, k_new
        hist.append(k)
        if conv:
            break
    # [end: sweep]
    x = 0.5 * (edges[1:] + edges[:-1])
    scale = 1.0 / phi1.max()
    return Solution(x, edges, vol, reg, phi1 * scale, phi2 * scale,
                    float(k), it, mats, hist)


def dominance_ratio(sol_k_history: list[float]) -> float:
    """Estimate of the dominance ratio from successive k changes."""
    d = np.diff(sol_k_history)
    d = d[np.abs(d) > 0]
    return float(np.median(d[1:] / d[:-1])) if len(d) > 2 else float("nan")


# -------------------------------------------------------------- HRR cylinder

def hrr_regions(fuel_mat: Mat, refl: Mat, trap: Mat, r_trap: float,
                fuel_area: float,
                refl_width: float) -> list[tuple[Mat, float]]:
    """Equivalent cylinder: water trap of radius r_trap, a fuel annulus of
    fixed area, then the reflector (A-181)."""
    r_fuel = math.sqrt(r_trap ** 2 + fuel_area / math.pi)
    out = []
    if r_trap > 0:
        out.append((trap, r_trap))
    out.append((fuel_mat, r_fuel - r_trap))
    out.append((refl, refl_width))
    return out


def trap_metrics(sol: Solution, trap_index: int | None,
                 fuel_index: int) -> dict:
    """Flux-trap figures of merit at fixed total fission source (power):
    thermal flux at the centre and averaged over the trap, the fuel-average
    thermal and fast fluxes, and the radial power peaking in the fuel."""
    p = sol.total_source()
    fuel = sol.region == fuel_index
    q = sol.source()
    out = {
        "k": sol.k,
        "phi2_fuel": sol.average(sol.phi2, fuel) / p,
        "phi1_fuel": sol.average(sol.phi1, fuel) / p,
        "phi2_centre": float(sol.phi2[0]) / p,
        "phi1_centre": float(sol.phi1[0]) / p,
        "peaking": float(q[fuel].max() / sol.average(q, fuel)),
    }
    if trap_index is not None:
        trap = sol.region == trap_index
        out["phi2_trap"] = sol.average(sol.phi2, trap) / p
        out["phi1_trap"] = sol.average(sol.phi1, trap) / p
    else:
        out["phi2_trap"] = out["phi2_centre"]
        out["phi1_trap"] = out["phi1_centre"]
    return out


def reactivity(k: float, k_ref: float) -> float:
    """rho(k) - rho(k_ref) = 1/k_ref - 1/k."""
    return 1.0 / k_ref - 1.0 / k


def peak_position(x: np.ndarray, y: np.ndarray,
                  x_min: float) -> tuple[float, float]:
    """Position and value of the largest y at x >= x_min (parabolic refine)."""
    idx = np.where(x >= x_min)[0]
    i = idx[np.argmax(y[idx])]
    if 0 < i < len(x) - 1:
        y0, y1, y2 = y[i - 1], y[i], y[i + 1]
        den = y0 - 2 * y1 + y2
        if den != 0:
            dx = 0.5 * (y0 - y2) / den
            h = x[i + 1] - x[i]
            return float(x[i] + dx * h), float(y1 - 0.25 * (y0 - y2) * dx)
    return float(x[i]), float(y[i])


def richardson_order(e_coarse: float, e_mid: float, e_fine: float) -> float:
    """Observed order of convergence from three results with halved steps."""
    ratio = abs(e_coarse - e_mid) / abs(e_mid - e_fine)
    return math.log(ratio) / math.log(2.0)


# ------------------------------------------- v4 additions (lessons, Ch 10)

def slab_reduced(c: Mat, r: Mat, a: float, t: float,
                 k: float = 1.0) -> np.ndarray:
    """The 4x4 interface system of slab_matrix with the reflector amplitudes
    F and G eliminated (eq-ch10-reduced): a 2x2 matrix acting on (A, C).
    Row 1: fast current balance after F = phi1(a)/t1; row 2: thermal current
    balance after G = (phi2(a) - s_r phi1(a))/t2."""
    mu2, nu2 = bucklings(c, k)
    mu, nu = math.sqrt(mu2), math.sqrt(nu2)
    s_mu, s_nu = coupling(c, mu2), coupling(c, -nu2)
    k1, k2, sr = reflector_params(r)
    t1, t2 = _th(k1 * t), _th(k2 * t)
    cm, sm = math.cos(mu * a), math.sin(mu * a)
    tn = math.tanh(nu * a)
    m11 = c.D1 * mu * sm - r.D1 * k1 * cm / t1
    m12 = -c.D1 * nu * tn - r.D1 * k1 / t1
    m21 = (c.D2 * s_mu * mu * sm - r.D2 * sr * k1 * cm / t1
           - r.D2 * k2 * cm * (s_mu - sr) / t2)
    m22 = (-c.D2 * s_nu * nu * tn - r.D2 * sr * k1 / t1
           - r.D2 * k2 * (s_nu - sr) / t2)
    return np.array([[m11, m12], [m21, m22]])


def slab_reduced_det(c: Mat, r: Mat, a: float, t: float,
                     k: float = 1.0) -> float:
    m = slab_reduced(c, r, a, t, k)
    return float(m[0, 0] * m[1, 1] - m[0, 1] * m[1, 0])


def slab_amplitudes(c: Mat, r: Mat, a: float, t: float,
                    k: float = 1.0) -> dict:
    """A, C, F, G of the reflected slab at eigenvalue k, scaled so that
    phi1(0) = A + C/cosh(nu a) = 1 (eq-ch10-general-slab)."""
    m = slab_reduced(c, r, a, t, k)
    mu2, nu2 = bucklings(c, k)
    mu, nu = math.sqrt(mu2), math.sqrt(nu2)
    s_mu, s_nu = coupling(c, mu2), coupling(c, -nu2)
    k1, k2, sr = reflector_params(r)
    t1, t2 = _th(k1 * t), _th(k2 * t)
    A = 1.0
    C = -m[0, 0] / m[0, 1] * A
    norm = A + C / math.cosh(nu * a)
    A, C = A / norm, C / norm
    cm = math.cos(mu * a)
    p1a = A * cm + C
    p2a = s_mu * A * cm + s_nu * C
    F = p1a / t1
    G = (p2a - sr * p1a) / t2
    return dict(A=A, C=C, F=F, G=G, phi1_a=p1a, phi2_a=p2a, s_mu=s_mu,
                s_nu=s_nu, s_r=sr, mu=mu, nu=nu, k1=k1, k2=k2)


def reflector_peak_semi_inf(r: Mat, F: float, G: float) -> float:
    """Distance from the interface of the thermal maximum in a semi-infinite
    reflector, phi2 = G exp(-k2 y) + s_r F exp(-k1 y) (eq-ch10-peak-x);
    nan if there is no interior maximum."""
    k1, k2, sr = reflector_params(r)
    arg = -k2 * G / (k1 * sr * F)
    if arg <= 0 or k2 == k1:
        return float("nan")
    y = math.log(arg) / (k2 - k1)
    return y if y > 0 else float("nan")


def _zn(kap: float, r_in: float, r_out: float):
    """Reflector radial function vanishing at r_out, normalised to 1 at
    r_in, and its logarithmic slope at r_in: Z = I0 K0(k ro) - K0 I0(k ro)
    (r_out = inf: K0)."""
    from scipy.special import i0, i1, k0, k1
    if math.isinf(r_out):
        return lambda rr: k0(kap * rr) / k0(kap * r_in), \
            -kap * k1(kap * r_in) / k0(kap * r_in)
    ko, io = k0(kap * r_out), i0(kap * r_out)
    z_in = i0(kap * r_in) * ko - k0(kap * r_in) * io
    dz_in = kap * (i1(kap * r_in) * ko + k1(kap * r_in) * io)
    return (lambda rr: (i0(kap * rr) * ko - k0(kap * rr) * io) / z_in,
            dz_in / z_in)


def cyl_matrix(c: Mat, r: Mat, rad: float, t: float,
               k: float = 1.0) -> np.ndarray:
    """4x4 interface matrix of a two-group reflected cylinder (core radius
    rad, reflector thickness t, zero flux at rad + t; eq-ch10-cyl-det).
    Unknowns [A, C, F, G]: core phi1 = A J0(mu r) + C I0(nu r)/I0(nu rad),
    reflector phi1 = F Z1(r), phi2 = G Z2(r) + s_r F Z1(r)."""
    from scipy.special import i0, i1, j0, j1
    mu2, nu2 = bucklings(c, k)
    mu, nu = math.sqrt(mu2), math.sqrt(nu2)
    s_mu, s_nu = coupling(c, mu2), coupling(c, -nu2)
    k1, k2, sr = reflector_params(r)
    _, l1 = _zn(k1, rad, rad + t)
    _, l2 = _zn(k2, rad, rad + t)
    jj0, jj1 = j0(mu * rad), j1(mu * rad)
    q = i1(nu * rad) / i0(nu * rad)
    return np.array([
        [jj0, 1.0, -1.0, 0.0],
        [s_mu * jj0, s_nu, -sr, -1.0],
        [c.D1 * mu * jj1, -c.D1 * nu * q, r.D1 * l1, 0.0],
        [c.D2 * s_mu * mu * jj1, -c.D2 * s_nu * nu * q, r.D2 * sr * l1,
         r.D2 * l2],
    ])


def cyl_k(c: Mat, r: Mat, rad: float, t: float) -> float:
    """Fundamental k of the two-group reflected cylinder: the largest k at
    which det(cyl_matrix) changes sign with mu rad below the J0 zero."""
    kmax = kinf(c) * (1 - 1e-9)
    ks = np.linspace(kmax, 0.3, 800)
    def f(kk):
        return float(np.linalg.det(cyl_matrix(c, r, rad, t, kk)))
    vals = [f(kk) for kk in ks]
    for i in range(len(ks) - 1):
        mu = math.sqrt(bucklings(c, ks[i])[0])
        if mu * rad >= J0_ZERO:
            break
        if vals[i] * vals[i + 1] < 0:
            return brentq(f, ks[i + 1], ks[i], xtol=1e-13)
    raise ValueError("no root found")


def edge_value(sol: "Solution", phi: np.ndarray, i_left: int,
               d_left: float, d_right: float) -> float:
    """Flux on the face between cells i_left and i_left + 1 of a
    finite-volume solution (current continuity: D-weighted mean)."""
    hl = sol.edges[i_left + 1] - sol.edges[i_left]
    hr = sol.edges[i_left + 2] - sol.edges[i_left + 1]
    wl, wr = d_left / (hl / 2), d_right / (hr / 2)
    return float((wl * phi[i_left] + wr * phi[i_left + 1]) / (wl + wr))


def trap_interior(w: Mat, rt: float, phi1_e: float, phi2_e: float,
                  rr: float = 0.0) -> tuple[float, float]:
    """Fast and thermal flux inside a non-multiplying water cylinder of
    radius rt, regular at the axis, from the fluxes on its surface
    (eq-ch10-trap-interior): phi1 = F I0(k1 r), phi2 = G I0(k2 r) +
    s_r F I0(k1 r)."""
    from scipy.special import i0
    k1, k2, sr = reflector_params(w)
    F = phi1_e / i0(k1 * rt)
    G = (phi2_e - sr * phi1_e) / i0(k2 * rt)
    return float(F * i0(k1 * rr)), float(G * i0(k2 * rr) + sr * F * i0(k1 * rr))


def depression_fit(dsa: list[float], ratio: list[float]) -> float:
    """Sigma_eff of phi/phi0 = 1/(1 + dSa/Sigma_eff) by least squares on
    1/ratio - 1 = dSa/Sigma_eff through the origin (eq-ch10-depression)."""
    x = np.array(dsa, dtype=float)
    y = 1.0 / np.array(ratio, dtype=float) - 1.0
    slope = float(np.dot(x, y) / np.dot(x, x))
    return 1.0 / slope
