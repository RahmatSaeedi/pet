"""Chapter 47 pure models: soil, stress, bearing capacity, settlement, groundwater,
drainage, pavements and firewater. Every function is a closed form or a small
numerical method taught in the chapter; no inputs live here (they are in
data/register.d/ch47.yml, group gt, tag c).

Sign and unit conventions: kN, m, kPa (= kN/m2), unit weights in kN/m3, depth
positive downward, compressive stress positive.
"""
from __future__ import annotations

import math

import numpy as np
from scipy import integrate, stats
from scipy.optimize import minimize

GW = 9.81  # unit weight of water, kN/m3 (g = 9.81 m/s2, rho_w = 1000 kg/m3)


# ------------------------------------------------------------------ phases
def unit_weights(Gs: float, e: float, Sr: float = 1.0) -> dict:
    """Phase relations: Gs particle specific gravity, e void ratio, Sr degree of saturation."""
    return {
        "n": e / (1.0 + e),
        "gamma_d": Gs * GW / (1.0 + e),
        "gamma": (Gs + Sr * e) * GW / (1.0 + e),
        "gamma_sat": (Gs + e) * GW / (1.0 + e),
        "gamma_sub": (Gs - 1.0) * GW / (1.0 + e),
        "w": Sr * e / Gs,
    }


def layer_gamma(layers: dict, i: int, saturated: bool) -> float:
    """Unit weight of layer i: saturated below the water table; above it the layer has
    degree of saturation Sr_above, except the clay, which stays saturated."""
    Sr = 1.0 if (saturated or layers["names"][i] == "clay") else layers["Sr_above"]
    return unit_weights(layers["Gs"][i], layers["e"][i], Sr)["gamma"]


def stress_profile(layers: dict, z: float, z_w: float) -> tuple[float, float, float]:
    """Total vertical stress, pore pressure and effective stress at depth z."""
    sv = 0.0
    for i in range(len(layers["top_m"])):
        a, b = layers["top_m"][i], min(layers["bottom_m"][i], z)
        if b <= a:
            continue
        dry = max(0.0, min(b, z_w) - a)
        wet = (b - a) - dry
        sv += layer_gamma(layers, i, False) * dry + layer_gamma(layers, i, True) * wet
    u = GW * max(0.0, z - z_w)
    return sv, u, sv - u


# ------------------------------------------------------------------ strength
def ka(phi_deg: float) -> float:
    s = math.sin(math.radians(phi_deg))
    return (1.0 - s) / (1.0 + s)


def kp(phi_deg: float) -> float:
    return 1.0 / ka(phi_deg)


def principal_ratio(phi_deg: float) -> float:
    """sigma1/sigma3 at Mohr-Coulomb failure for c = 0 (equal to Kp)."""
    return kp(phi_deg)


def fit_line(x, y):
    """Least-squares straight line y = a + b x with standard errors (n-2 dof)."""
    x = np.asarray(x, float)
    y = np.asarray(y, float)
    n = len(x)
    xm, ym = x.mean(), y.mean()
    sxx = float(((x - xm) ** 2).sum())
    b = float(((x - xm) * (y - ym)).sum() / sxx)
    a = ym - b * xm
    res = y - (a + b * x)
    s2 = float((res ** 2).sum() / (n - 2))
    se_b = math.sqrt(s2 / sxx)
    se_a = math.sqrt(s2 * (1.0 / n + xm ** 2 / sxx))
    return {"a": float(a), "b": b, "s": math.sqrt(s2), "se_a": se_a, "se_b": se_b, "n": n, "sxx": sxx, "xm": float(xm)}


def tcrit(n_minus_1: int, p: float = 0.95) -> float:
    return float(stats.t.ppf(p, n_minus_1))


def char_mean(x, p: float = 0.95) -> float:
    """Cautious estimate of the MEAN: m - t s / sqrt(n) (one-sided confidence p)."""
    x = np.asarray(x, float)
    n = len(x)
    return float(x.mean() - tcrit(n - 1, p) * x.std(ddof=1) / math.sqrt(n))


def char_fractile(x, p: float = 0.95) -> float:
    """Cautious estimate of a 5 % FRACTILE of the population: m - t s sqrt(1 + 1/n)."""
    x = np.asarray(x, float)
    n = len(x)
    return float(x.mean() - tcrit(n - 1, p) * x.std(ddof=1) * math.sqrt(1.0 + 1.0 / n))


# ------------------------------------------------------------------ sampling
def p_hit_grid(d: float, s: float) -> float:
    """Probability that a circular body of diameter d (random position) contains
    at least one point of a square grid of spacing s, for d <= s: pi d^2 / (4 s^2)."""
    if d >= s * math.sqrt(2.0):
        return 1.0
    if d <= s:
        return math.pi * d * d / (4.0 * s * s)
    # between s and s sqrt(2): area of the union of circles of radius d/2 around the
    # grid points inside one cell, computed on a 2001 x 2001 pixel grid (error about 1e-3)
    r = d / 2.0
    xs = np.linspace(0.0, s / 2.0, 2001)
    ys = np.linspace(0.0, s / 2.0, 2001)
    X, Y = np.meshgrid(xs, ys)
    D = np.minimum.reduce([np.hypot(X, Y), np.hypot(s - X, Y), np.hypot(X, s - Y), np.hypot(s - X, s - Y)])
    return float((D <= r).mean())


def p_hit_mc(d: float, s: float, n: int, seed: int):
    rng = np.random.default_rng(seed)
    cx = rng.random(n) * s
    cy = rng.random(n) * s
    dx = np.minimum(cx, s - cx)
    dy = np.minimum(cy, s - cy)
    hit = np.hypot(dx, dy) <= d / 2.0
    p = float(hit.mean())
    return p, math.sqrt(p * (1.0 - p) / n)


# ------------------------------------------------------------------ stresses under loads
def bous_point(Q: float, r: float, z: float) -> float:
    R = math.hypot(r, z)
    return 3.0 * Q * z ** 3 / (2.0 * math.pi * R ** 5)


def circle_center(q: float, a: float, z: float) -> float:
    """Vertical stress under the centre of a uniform circular load of radius a."""
    return q * (1.0 - (1.0 / (1.0 + (a / z) ** 2)) ** 1.5)


def strip_center(q: float, B: float, z: float) -> float:
    """Vertical stress under the centre line of a uniform strip of width B."""
    return 2.0 * q / math.pi * (math.atan(B / (2.0 * z)) + (B * z / 2.0) / (B * B / 4.0 + z * z))


def strip_numeric(q: float, B: float, z: float, x: float = 0.0) -> float:
    f = lambda xi: 2.0 * z ** 3 / (math.pi * ((x - xi) ** 2 + z * z) ** 2)
    v, _ = integrate.quad(f, -B / 2.0, B / 2.0, epsabs=1e-13, epsrel=1e-12)
    return q * v


def circle_numeric(q: float, a: float, z: float, nr: int = 400, nt: int = 400) -> float:
    """Sum of Boussinesq point loads over the disc (polar midpoint rule)."""
    dr = a / nr
    dt = 2.0 * math.pi / nt
    tot = 0.0
    for i in range(nr):
        r = (i + 0.5) * dr
        tot += bous_point(q * r * dr * dt, r, z) * nt  # symmetric: nt equal terms
    return tot


def rect_center(q: float, Lx: float, Ly: float, z: float) -> float:
    """Stress under the centre of a uniform rectangle by numerical integration of
    the Boussinesq point-load formula (four corner blocks)."""
    f = lambda y, x: 3.0 * z ** 3 / (2.0 * math.pi * (x * x + y * y + z * z) ** 2.5)
    v, _ = integrate.dblquad(f, 0.0, Lx / 2.0, 0.0, Ly / 2.0, epsabs=1e-12, epsrel=1e-10)
    return 4.0 * q * v


def two_to_one(q: float, Lx: float, Ly: float, z: float) -> float:
    return q * Lx * Ly / ((Lx + z) * (Ly + z))


# ------------------------------------------------------------------ bearing capacity
def nq_prandtl(phi_deg: float) -> float:
    p = math.radians(phi_deg)
    return math.exp(math.pi * math.tan(p)) * math.tan(math.pi / 4.0 + p / 2.0) ** 2


def nc_prandtl(phi_deg: float) -> float:
    if phi_deg < 1e-9:
        return math.pi + 2.0
    return (nq_prandtl(phi_deg) - 1.0) / math.tan(math.radians(phi_deg))


def _ub_eval(phi: float, n: int, x, g: float, q: float, B: float = 1.0):
    """Kinematic upper bound (zero-cohesion soil, associated flow) for a strip footing
    on the surface, symmetric fan mechanism, right half.

    x = [psi, thE, beta, d_1..d_n]: central wedge base angle, end angle of the fan,
    angle of the outer failure line to the surface and the increments of ln r between
    successive rays. Returns Nq (g = 0) or Ngamma (q = 0); 1e9 when inadmissible."""
    psi, thE, beta = x[0], x[1], x[2]
    d = x[3:]
    t = math.tan(phi)
    if not (0.05 < psi < 1.5 and 0.02 < beta < 1.5 and thE < 2.0 * math.pi - 0.02):
        return 1e9
    H = B / 2.0 * math.tan(psi)
    r0 = (B / 2.0) / math.cos(psi)
    th = [math.pi + psi + (thE - (math.pi + psi)) * k / n for k in range(n + 1)]
    lr = [math.log(r0)]
    for k in range(n):
        lr.append(lr[-1] + d[k])
    r = np.exp(lr)
    P = [np.array([r[k] * math.cos(th[k]), r[k] * math.sin(th[k])]) for k in range(n + 1)]
    A = np.zeros(2)
    dep = -P[n][1]
    if dep <= 0:
        return 1e9
    xD = P[n][0] + dep / math.tan(beta)
    D = np.array([xD, 0.0])
    blocks = [((A, P[j - 1], P[j]), (P[j - 1], P[j])) for j in range(1, n + 1)]
    blocks.append(((A, P[n], D), (P[n], D)))

    def area(v):
        a, b, c = v
        return 0.5 * abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0]))

    u = np.array([0.0, -1.0])
    Q = -g * 0.5 * (B / 2.0) * H
    for j, (v, ch) in enumerate(blocks):
        p0, p1 = ch
        tau = (p1 - p0) / np.linalg.norm(p1 - p0)
        nu = np.array([-tau[1], tau[0]])
        if np.dot(nu, A - (p0 + p1) / 2.0) < 0:
            nu = -nu
        gd = tau + t * nu
        e = np.array([math.cos(th[j]), math.sin(th[j])])
        nn = np.array([-math.sin(th[j]), math.cos(th[j])])
        try:
            lm, s = np.linalg.solve(np.column_stack([gd, -(-e + t * nn)]), u)
        except np.linalg.LinAlgError:
            return 1e9
        if lm <= 0 or s <= 0:
            return 1e9
        u = lm * gd
        Q += g * area(v) * u[1]
        if j == len(blocks) - 1:
            Q += q * xD * u[1]
    return 4.0 * Q / (g * B * B) if g > 0 else Q / ((B / 2.0) * q)


def ub_factor(phi_deg: float, n: int, which: str, free_radii: bool, restarts: int = 3):
    """Best upper bound over the mechanism parameters (Nelder-Mead from several starts).

    which = 'q' (weightless soil with surcharge) or 'gamma' (soil with weight)."""
    phi = math.radians(phi_deg)
    g, q = (0.0, 1.0) if which == "q" else (1.0, 0.0)
    t = math.tan(phi)
    best = (1e9, None)
    rng = np.random.default_rng(47)
    for k in range(restarts):
        psi = math.radians(phi_deg / 2.0 + 45.0 + (rng.random() - 0.5) * 20.0)
        thE = math.pi + psi + math.radians(75.0 + 20.0 * rng.random())
        thE = min(thE, 2.0 * math.pi - 0.1)
        dk = (thE - math.pi - psi) / n * t
        x = np.array([psi, thE, math.radians(25.0 + 10.0 * rng.random())] + [dk] * n)
        if free_radii:
            f = lambda z: _ub_eval(phi, n, z, g, q)
            for _ in range(3):
                r = minimize(f, x, method="Nelder-Mead",
                             options=dict(xatol=1e-9, fatol=1e-12, maxiter=8000, maxfev=8000, adaptive=True))
                x = r.x
            val = r.fun
        else:
            def f(z):
                zz = np.array([z[0], z[1], z[2]] + [(z[1] - math.pi - z[0]) / n * t] * n)
                return _ub_eval(phi, n, zz, g, q)
            x3 = x[:3]
            for _ in range(3):
                r = minimize(f, x3, method="Nelder-Mead",
                             options=dict(xatol=1e-10, fatol=1e-13, maxiter=4000, adaptive=True))
                x3 = r.x
            val = r.fun
            x = np.array([x3[0], x3[1], x3[2]] + [(x3[1] - math.pi - x3[0]) / n * t] * n)
        if val < best[0]:
            best = (float(val), x)
    return best


def ub_combined(phi_deg: float, n: int, g: float, q: float, B: float) -> float:
    """Upper bound of q_u for soil weight and surcharge TOGETHER (one mechanism for both)."""
    t = math.tan(math.radians(phi_deg))
    best = 1e9
    rng = np.random.default_rng(47)
    for _ in range(3):
        psi = math.radians(phi_deg / 2.0 + 45.0 + (rng.random() - 0.5) * 20.0)
        thE = min(math.pi + psi + math.radians(75.0 + 20.0 * rng.random()), 2.0 * math.pi - 0.1)
        x = np.array([psi, thE, math.radians(30.0)] + [(thE - math.pi - psi) / n * t] * n)
        for _ in range(3):
            res = minimize(lambda z: _ub_eval(math.radians(phi_deg), n, z, g, q, B), x, method="Nelder-Mead",
                           options=dict(xatol=1e-9, fatol=1e-12, maxiter=8000, maxfev=8000, adaptive=True))
            x = res.x
        best = min(best, float(res.fun))
    return best * g * B / 2.0


def ngamma_surcharge(phi_deg: float, lam: float, Nmin: float, Nmax: float) -> float:
    """N_gamma of a rough strip with surcharge ratio lam = q/(gamma B): fitted formula of
    Han et al. 2016 (eqs. 27 and 30, p = 0.75; stated accuracy 2 %), with their table values
    Nmin (no surcharge) and Nmax (very large lam)."""
    t = math.tan(math.radians(phi_deg))
    A0 = 0.22 * t ** 3 + 0.684 * t ** 2 - 0.042 * t + 0.354
    return Nmin + (Nmax - Nmin) / (1.0 + (A0 / lam) ** 0.75)


def terzaghi_strip(c: float, q: float, gamma: float, B: float, Nc: float, Nq: float, Ng: float) -> float:
    """Ultimate bearing pressure of a strip footing (superposition of three terms)."""
    return c * Nc + q * Nq + 0.5 * gamma * B * Ng


def gamma_eff_water(gamma: float, gamma_sat: float, zw_below_base: float, B: float) -> float:
    """Unit weight for the weight term when the water table lies zw below the base:
    depth-weighted average over the depth B of the failure zone."""
    gsub = gamma_sat - GW
    if zw_below_base <= 0.0:
        return gsub
    if zw_below_base >= B:
        return gamma
    return gsub + (zw_below_base / B) * (gamma - gsub)


def contact_pressure(Q: float, B: float, e: float) -> tuple[float, float]:
    """Maximum and minimum contact pressure under a strip (per metre) for load Q
    at eccentricity e, linear distribution; valid for e <= B/6."""
    return Q / B * (1.0 + 6.0 * e / B), Q / B * (1.0 - 6.0 * e / B)


def meyerhof_width(B: float, e: float) -> float:
    return B - 2.0 * e


# ------------------------------------------------------------------ settlement
def constrained_modulus(E: float, nu: float) -> float:
    return E * (1.0 - nu) / ((1.0 + nu) * (1.0 - 2.0 * nu))


def immediate_1d(dsig_fun, M: float, z0: float, z1: float, n: int = 400) -> float:
    zs = np.linspace(z0, z1, n + 1)
    mid = 0.5 * (zs[:-1] + zs[1:])
    dz = np.diff(zs)
    return float(sum(dsig_fun(z) * h / M for z, h in zip(mid, dz)))


def consolidation_settlement(Cc: float, e0: float, H: float, s0: float, ds: float) -> float:
    return Cc * H / (1.0 + e0) * math.log10((s0 + ds) / s0)


def u_avg_series(Tv: float, terms: int = 200) -> float:
    s = 0.0
    for k in range(terms):
        M = math.pi / 2.0 * (2 * k + 1)
        s += 2.0 / (M * M) * math.exp(-M * M * Tv)
    return 1.0 - s


def tv_for_u(U: float) -> float:
    lo, hi = 0.0, 5.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if u_avg_series(mid) < U:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def u_excess_series(z_over_H: float, Tv: float, terms: int = 400) -> float:
    """u/u0 at depth fraction z/H (H = drainage path, z from the drained face)."""
    s = 0.0
    for k in range(terms):
        M = math.pi / 2.0 * (2 * k + 1)
        s += 2.0 / M * math.sin(M * z_over_H) * math.exp(-M * M * Tv)
    return s


def consolidation_fd(Tv_end: float, nz: int = 100, dtv: float | None = None):
    """Finite-difference solution of du/dTv = d2u/dZ2 on 0<=Z<=1 (drained at Z = 0,
    impermeable at Z = 1, u0 = 1), explicit scheme; returns Z, u, average U."""
    dz = 1.0 / nz
    if dtv is None:
        dtv = 0.4 * dz * dz
    u = np.ones(nz + 1)
    u[0] = 0.0
    t = 0.0
    while t < Tv_end - 1e-15:
        h = min(dtv, Tv_end - t)
        un = u.copy()
        un[1:-1] = u[1:-1] + h / dz ** 2 * (u[2:] - 2.0 * u[1:-1] + u[:-2])
        un[-1] = u[-1] + h / dz ** 2 * 2.0 * (u[-2] - u[-1])  # mirror at the sealed end
        un[0] = 0.0
        u = un
        t += h
    Z = np.linspace(0.0, 1.0, nz + 1)
    U = 1.0 - float(np.trapezoid(u, Z))
    return Z, u, U


def raft_tilt(Q: float, e: float, B: float, L: float, ks: float):
    """Winkler raft: settlement of the centre and rotation from load Q (kN) with
    eccentricity e (m) along B: w0 = Q/(ks A), theta = Q e/(ks I), I = L B^3/12."""
    A = B * L
    I = L * B ** 3 / 12.0
    return Q / (ks * A), Q * e / (ks * I)


# ------------------------------------------------------------------ groundwater
def uplift_fs(W: float, area: float, h_w: float) -> float:
    return W / (GW * h_w * area)


def critical_gradient(Gs: float, e: float) -> float:
    return (Gs - 1.0) / (1.0 + e)


def well_unconfined(k: float, H: float, h: float, R: float, r: float) -> float:
    return math.pi * k * (H * H - h * h) / math.log(R / r)


def well_confined(k: float, D: float, H: float, h: float, R: float, r: float) -> float:
    return 2.0 * math.pi * k * D * (H - h) / math.log(R / r)


def drawdown_unconfined(k: float, H: float, Q: float, R: float, r: float) -> float:
    """Head h(r) from h^2 = H^2 - Q ln(R/r) / (pi k)."""
    v = H * H - Q * math.log(R / r) / (math.pi * k)
    return math.sqrt(max(v, 0.0))


def seepage_velocity(k: float, i: float, n: float) -> float:
    return k * i / n


def retardation(rho_b: float, Kd_mL_g: float, n: float) -> float:
    """R = 1 + rho_b Kd / n with rho_b in kg/m3 and Kd in mL/g (= L/kg): rho_b Kd is
    kg/m3 x 1e-3 m3/kg = 1e-3 x ...; Kd(mL/g) x rho_b(kg/m3) x 1e-3 = dimensionless."""
    return 1.0 + rho_b * Kd_mL_g * 1.0e-3 / n


def decay_in_transit(half_life_s: float, t_s: float) -> float:
    return math.exp(-math.log(2.0) * t_s / half_life_s)


# ------------------------------------------------------------------ rainfall and drainage
def idf(a: float, b: float, c: float, t_min: float) -> float:
    return a / (t_min + b) ** c


def rational_Q(C: float, i_mm_h: float, A_ha: float) -> float:
    """Peak discharge in m3/s: C i A with i in mm/h and A in ha divided by 360."""
    return C * i_mm_h * A_ha / 360.0


def sheet_tc_min(n: float, L: float, S: float, i_mm_h: float) -> float:
    """Kinematic-wave equilibrium time (min) for overland flow of length L, slope S,
    Manning n and rainfall intensity i: t = (n L / (sqrt(S) i^(2/3)))^(3/5), i in m/s."""
    i = i_mm_h / 1000.0 / 3600.0
    t = (n * L / (math.sqrt(S) * i ** (2.0 / 3.0))) ** 0.6
    return t / 60.0


def kinematic_wave_fd(n: float, L: float, S: float, i_mm_h: float, nx: int = 200, t_end_s: float = 3600.0):
    """Upwind finite-difference solution of dh/dt + dq/dx = i, q = (sqrt(S)/n) h^(5/3).
    Returns the first time (s) at which the outflow reaches 98 % of i L, and the
    outflow history."""
    i = i_mm_h / 1000.0 / 3600.0
    alpha = math.sqrt(S) / n
    dx = L / nx
    h = np.zeros(nx)
    t = 0.0
    hist = []
    t98 = None
    while t < t_end_s:
        q = alpha * h ** (5.0 / 3.0)
        cmax = max(alpha * (5.0 / 3.0) * max(h.max(), 1e-9) ** (2.0 / 3.0), 1e-9)
        dt = min(0.4 * dx / cmax, 1.0)
        qin = np.concatenate(([0.0], q[:-1]))
        h = np.maximum(h + dt / dx * (qin - q) + dt * i, 0.0)
        t += dt
        qout = alpha * h[-1] ** (5.0 / 3.0)
        hist.append((t, qout))
        if t98 is None and qout >= 0.98 * i * L:
            t98 = t
    return t98, hist


def manning_full_D(Q: float, n: float, S: float) -> float:
    """Diameter (m) of a circular pipe flowing just full: D = (4^(5/3) Q n / (pi sqrt(S)))^(3/8)."""
    return (4.0 ** (5.0 / 3.0) * Q * n / (math.pi * math.sqrt(S))) ** (3.0 / 8.0)


def manning_full_Q(D: float, n: float, S: float) -> float:
    A = math.pi * D * D / 4.0
    R = D / 4.0
    return A * R ** (2.0 / 3.0) * math.sqrt(S) / n


def manning_partial(D: float, n: float, S: float, y: float):
    """Flow and velocity in a circular pipe at depth y (0 < y <= D)."""
    th = 2.0 * math.acos(1.0 - 2.0 * y / D)
    A = D * D / 8.0 * (th - math.sin(th))
    P = D * th / 2.0
    R = A / P
    V = R ** (2.0 / 3.0) * math.sqrt(S) / n
    return A * V, V


def tri_hydrograph(Qp: float, tb: float, t: float) -> float:
    if t <= 0 or t >= tb:
        return 0.0
    return Qp * (t / (tb / 2.0) if t <= tb / 2.0 else (tb - t) / (tb / 2.0))


def detention_const(Qp: float, tb: float, Qo: float) -> float:
    """Storage needed to cut a symmetric triangular hydrograph to a constant Qo."""
    return 0.5 * tb * (Qp - Qo) ** 2 / Qp


def level_pool(Qp: float, tb: float, A: float, Cd: float, d_o: float, dt: float = 1.0):
    """Level-pool routing with an orifice at the base: A dh/dt = Qin - Cd Ao sqrt(2 g h)."""
    Ao = math.pi * d_o * d_o / 4.0
    h = 0.0
    t = 0.0
    hmax = 0.0
    Qomax = 0.0
    Vmax = 0.0
    while t < 5.0 * tb:
        qin = tri_hydrograph(Qp, tb, t)
        qo = Cd * Ao * math.sqrt(2.0 * 9.81 * max(h, 0.0))
        h = max(h + dt * (qin - qo) / A, 0.0)
        t += dt
        hmax = max(hmax, h)
        Qomax = max(Qomax, qo)
        Vmax = max(Vmax, h * A)
    return hmax, Qomax, Vmax


# ------------------------------------------------------------------ hold-up and detection
def holdup_time_h(T_half_h: float, C0: float, Cr: float) -> float:
    return T_half_h * math.log2(C0 / Cr) if C0 > Cr else 0.0


def currie(B: float, ka_: float = 1.645, kb: float = 1.645):
    """Critical level and detection limit (counts) for a net count from a gross count
    minus a background of equal duration: L_C = ka sqrt(2B); L_D = kb^2 + 2 kb sqrt(2B)
    when ka = kb (general: L_D = L_C + kb sqrt(L_D + 2B) solved exactly)."""
    sig0 = math.sqrt(2.0 * B)
    Lc = ka_ * sig0
    # L_D = Lc + kb sqrt(L_D + 2B): let y = L_D; (y - Lc)^2 = kb^2 (y + 2B)
    a = 1.0
    b = -(2.0 * Lc + kb * kb)
    c = Lc * Lc - kb * kb * 2.0 * B
    disc = b * b - 4.0 * a * c
    Ld = (-b + math.sqrt(disc)) / (2.0 * a)
    return Lc, Ld


def currie_mc(B: float, signal: float, n: int, seed: int, Lc: float):
    """Fraction of trials with net count above Lc: Poisson gross and background."""
    rng = np.random.default_rng(seed)
    g = rng.poisson(B + signal, n)
    b = rng.poisson(B, n)
    p = float(((g - b) > Lc).mean())
    return p, math.sqrt(p * (1.0 - p) / n)


# ------------------------------------------------------------------ pavements and slabs
def sigma_inverse_circle(p: float, a: float, q_allow: float) -> float:
    """Depth at which the centre stress of a circular load equals q_allow."""
    f = 1.0 - q_allow / p
    return a / math.sqrt(f ** (-2.0 / 3.0) - 1.0)


def beam_on_winkler(P: float, EI: float, kb: float):
    """Infinite beam on a Winkler foundation under a point load P: beta, w0, M0.
    kb = subgrade reaction modulus x beam width (kN/m2)."""
    beta = (kb / (4.0 * EI)) ** 0.25
    return beta, P * beta / (2.0 * kb), P / (4.0 * beta)


def beam_fd(P: float, EI: float, kb: float, Lhalf: float, nx: int = 2001):
    """Finite-difference solution of EI w4 + kb w = P delta (w4 = fourth derivative) on a
    beam of length 2 Lhalf with free ends (w2 = 0 and w3 = 0, eliminated with ghost
    nodes). Returns the deflection under the load and the largest bending moment."""
    from scipy import sparse
    from scipy.sparse.linalg import spsolve

    x = np.linspace(-Lhalf, Lhalf, nx)
    h = x[1] - x[0]
    N = nx
    c = EI / h ** 4
    A = sparse.lil_matrix((N, N))
    for i in range(2, N - 2):
        A[i, i - 2], A[i, i - 1], A[i, i], A[i, i + 1], A[i, i + 2] = c, -4 * c, 6 * c + kb, -4 * c, c
    A[0, 0], A[0, 1], A[0, 2] = 2 * c + kb, -4 * c, 2 * c
    A[1, 0], A[1, 1], A[1, 2], A[1, 3] = -2 * c, 5 * c + kb, -4 * c, c
    A[N - 1, N - 1], A[N - 1, N - 2], A[N - 1, N - 3] = 2 * c + kb, -4 * c, 2 * c
    A[N - 2, N - 1], A[N - 2, N - 2], A[N - 2, N - 3], A[N - 2, N - 4] = -2 * c, 5 * c + kb, -4 * c, c
    rhs = np.zeros(N)
    rhs[N // 2] = P / h
    w = spsolve(A.tocsr(), rhs)
    M = -EI * (w[:-2] - 2.0 * w[1:-1] + w[2:]) / h ** 2
    return float(w[N // 2]), float(np.abs(M).max())


def damage_ratio(axle_kN: float, ref_kN: float, m: float) -> float:
    return (axle_kN / ref_kN) ** m


# ------------------------------------------------------------------ firewater and logic
def retention_volume(flow_L_min: float, minutes: float, rain_mm: float, catch_m2: float, C: float,
                     spill_m3: float, freeboard: float) -> dict:
    fw = flow_L_min * minutes / 1000.0
    rain = rain_mm / 1000.0 * catch_m2 * C
    net = fw + rain + spill_m3
    return {"firewater": fw, "rain": rain, "spill": spill_m3, "sum": net, "design": net * (1.0 + freeboard)}


def p_both_fail(p1: float, p2: float, beta: float) -> float:
    """Two devices in series with a common-cause fraction beta of the smaller failure
    probability: beta min(p) + (1 - beta)^2 p1 p2 (a three-line beta-factor model)."""
    return beta * min(p1, p2) + (1.0 - beta) ** 2 * p1 * p2


def rect_point(q: float, xa: float, xb: float, ya: float, yb: float, z: float, x0: float, y0: float) -> float:
    """Stress at depth z below the plan point (x0, y0) from a uniform load q on the
    rectangle [xa, xb] x [ya, yb], by numerical integration of the point-load formula."""
    f = lambda y, x: 3.0 * z ** 3 / (2.0 * math.pi * (x * x + y * y + z * z) ** 2.5)
    v, _ = integrate.dblquad(f, xa - x0, xb - x0, ya - y0, yb - y0, epsabs=1e-11, epsrel=1e-9)
    return q * v


def exit_gradient_ratio(d, h, dh, z_top, z_floor, z_base, x_out, x_in):
    """Two-dimensional steady flow (Laplace) under a thin vertical wall, solved by the
    five-point finite-difference scheme on cells of size h (m), and the EXIT gradient
    next to the wall on the pit floor divided by the AVERAGE gradient dh/(dh+2d).

    Geometry (m, depth positive downward): the outside table is at z_top (constant head
    dh above the pit floor), the pit floor is at z_floor (head 0), the wall runs from
    z_top to z_floor + d, the sand rests on an impermeable base at z_base. The exit
    gradient is the head of the first cell below the floor next to the wall over h/2.
    All of z_floor - z_top, z_floor + d - z_top and z_base - z_top must be multiples of h."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as sl
    nxo, nxi = int(round(x_out / h)), int(round(x_in / h))
    nx, nz = nxo + nxi, int(round((z_base - z_top) / h))
    zc = z_top + (np.arange(nz) + 0.5) * h
    zt = z_floor + d
    act = np.ones((nx, nz), bool)
    act[nxo:, zc < z_floor] = False
    idx = -np.ones((nx, nz), int)
    idx[act] = np.arange(int(act.sum()))
    n = int(act.sum())
    rows, cols, vals, b = [], [], [], np.zeros(n)
    inv = 1.0 / h ** 2
    for i in range(nx):
        for j in range(nz):
            if not act[i, j]:
                continue
            p, diag = idx[i, j], 0.0
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                ii, jj = i + di, j + dj
                if 0 <= ii < nx and 0 <= jj < nz and act[ii, jj]:
                    if di != 0 and min(i, ii) == nxo - 1 and zc[j] < zt:
                        continue                      # the wall: no flux across it
                    rows.append(p); cols.append(idx[ii, jj]); vals.append(inv); diag -= inv
                elif dj == -1 and jj < 0 and i < nxo:  # outside table: head dh
                    diag -= 2 * inv; b[p] -= 2 * inv * dh
                elif dj == -1 and jj >= 0 and i >= nxo:  # pit floor: head 0
                    diag -= 2 * inv
            rows.append(p); cols.append(p); vals.append(diag)
    a = sp.csr_matrix((vals, (rows, cols)), shape=(n, n))
    u = sl.spsolve(a.tocsc(), b)
    head = np.full((nx, nz), np.nan)
    head[act] = u
    jf = int(np.argmax(zc > z_floor))
    return float(head[nxo, jf] / (h / 2.0) / (dh / (dh + 2.0 * d)))
