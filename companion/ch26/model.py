"""Chapter 26 model: self-shielding of targets (thermal and resonance), flux
depression around a target, mutual shadowing of several targets, pneumatic
transit and per-cycle capacity. Pure functions only (no file I/O); every
program and test imports these names.

Units: lengths in cm, cross sections in barns unless a name says macro (1/cm),
fluxes in n/(cm2 s), times in s. Labels eq-ch26-... refer to the chapter text.
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np
from scipy.special import expn, k0, k1, i0, i1

BARN = 1.0e-24
NA = 6.02214076e23


# --------------------------------------------------------------------------
# d: geometry and first-collision probabilities
# --------------------------------------------------------------------------
def mean_chord(shape: str, size: float) -> float:
    """Mean chord 4V/S of a convex body (Cauchy): slab of thickness `size`
    (both faces) 2 t, infinite cylinder of radius `size` 2 R, sphere 4R/3
    (eq-ch26-chord)."""
    if shape == "slab":
        return 2.0 * size
    if shape == "cyl":
        return 2.0 * size
    if shape == "sphere":
        return 4.0 * size / 3.0
    raise ValueError(shape)


def volume_over_surface(shape: str, size: float) -> float:
    """V/S per unit length (cylinder) or per unit area (slab); equals l/4."""
    return mean_chord(shape, size) / 4.0


def p_slab(tau):
    """Probability that a neutron entering a slab with the cosine law
    collides in it: 1 - 2 E3(tau), tau = Sigma_t t (eq-ch26-slab)."""
    return 1.0 - 2.0 * expn(3, np.asarray(tau, float))


def p_sphere(sigma_t: float, radius: float) -> float:
    """Same for a sphere of radius R: a = 2 Sigma R, integral of
    (1 - exp(-a mu)) 2 mu dmu = 1 - 2/a^2 + 2 (a + 1) e^-a / a^2."""
    a = 2.0 * sigma_t * radius
    if a < 1.0e-4:
        return 2.0 * a / 3.0 - a * a / 4.0
    return 1.0 - 2.0 / a ** 2 + 2.0 * (a + 1.0) * math.exp(-a) / a ** 2


@lru_cache(maxsize=4)
def _cyl_nodes(n: int) -> tuple[np.ndarray, np.ndarray]:
    """(weights, chord over 2R) of the entry directions of p_cyl, built once."""
    xp, wp = np.polynomial.legendre.leggauss(n)
    phi, wphi = 0.5 * math.pi * xp, 0.5 * math.pi * wp                  # (-pi/2, pi/2)
    al, wal = 0.5 * math.pi * (xp + 1.0), 0.5 * math.pi * wp            # (0, pi)
    ph, a = np.meshgrid(phi, al, indexing="ij")
    return np.outer(wphi, wal) * np.cos(ph) * np.sin(a) ** 2 / math.pi, np.cos(ph) / np.sin(a)


def p_cyl(sigma_t: float, radius: float, n: int = 400) -> float:
    """Infinite cylinder, cosine-law entry from the lateral surface: the
    chord in space is 2 R cos(phi) / sin(alpha) (phi in-plane angle to the
    normal, alpha polar angle to the axis); Gauss-Legendre in both angles."""
    w, c = _cyl_nodes(n)
    return float(np.sum(w * (1.0 - np.exp(-2.0 * sigma_t * radius * c))))


def p_collide(shape: str, size: float, sigma_t: float) -> float:
    """First-collision probability for the cosine-law entry, dispatching on
    the shape; `size` = thickness (slab) or radius."""
    if shape == "slab":
        return float(p_slab(sigma_t * size))
    if shape == "sphere":
        return p_sphere(sigma_t, size)
    if shape == "cyl":
        return p_cyl(sigma_t, size)
    raise ValueError(shape)


def p_collide_finite_cyl(radius: float, length: float, sigma_t: float, n: int = 400000,
                         seed: int = 26) -> tuple[float, float]:
    """First-collision probability and mean chord of a FINITE cylinder (end caps included)
    for the cosine-law entry: lines are drawn from the whole surface, area-weighted, with
    cosine-law directions into the body, and followed to where they leave. The mean chord
    comes out as 4V/S, which checks the sampling. Returns (P_c, mean chord)."""
    rng = np.random.default_rng(seed)
    a_lat, a_cap = 2.0 * math.pi * radius * length, math.pi * radius ** 2
    u = rng.random(n) * (a_lat + 2.0 * a_cap)
    lat = u < a_lat
    top = (u - a_lat) < a_cap
    ph = rng.random(n) * 2.0 * math.pi
    rr = np.where(lat, radius, radius * np.sqrt(rng.random(n)))
    z = np.where(lat, (rng.random(n) - 0.5) * length, np.where(top, 0.5 * length, -0.5 * length))
    pos = np.stack([rr * np.cos(ph), rr * np.sin(ph), z], 1)
    nrm = np.zeros((n, 3))
    nrm[lat, 0], nrm[lat, 1] = -np.cos(ph[lat]), -np.sin(ph[lat])
    nrm[~lat, 2] = np.where(top[~lat], -1.0, 1.0)
    r1, r2 = rng.random(n), rng.random(n) * 2.0 * math.pi
    ct, stt = np.sqrt(r1), np.sqrt(1.0 - r1)
    ref = np.where(np.abs(nrm[:, 2:3]) < 0.9, np.array([[0.0, 0.0, 1.0]]), np.array([[1.0, 0.0, 0.0]]))
    t1 = np.cross(nrm, ref)
    t1 /= np.linalg.norm(t1, axis=1, keepdims=True)
    t2 = np.cross(nrm, t1)
    d = ct[:, None] * nrm + (stt * np.cos(r2))[:, None] * t1 + (stt * np.sin(r2))[:, None] * t2
    a = d[:, 0] ** 2 + d[:, 1] ** 2
    b = pos[:, 0] * d[:, 0] + pos[:, 1] * d[:, 1]
    c = pos[:, 0] ** 2 + pos[:, 1] ** 2 - radius ** 2
    with np.errstate(divide="ignore", invalid="ignore"):
        disc = b * b - a * c
        s_lat = np.where((a > 1e-14) & (disc >= 0.0), (-b + np.sqrt(np.maximum(disc, 0.0))) / a, np.inf)
        s_z = np.where(d[:, 2] > 1e-14, (0.5 * length - pos[:, 2]) / d[:, 2],
                       np.where(d[:, 2] < -1e-14, (-0.5 * length - pos[:, 2]) / d[:, 2], np.inf))
    s = np.maximum(np.minimum(s_lat, s_z), 0.0)
    return float(np.mean(1.0 - np.exp(-sigma_t * s))), float(s.mean())


def g_finite_cyl(radius: float, length: float, sigma_a: float, sigma_s: float) -> tuple[float, float]:
    """G = P_abs / (Sigma_a l) of a FINITE cylinder, l = 4V/S, scattering by the same
    closure as g_from_xs. Returns (G, 4V/S)."""
    vol = math.pi * radius ** 2 * length
    surf = 2.0 * math.pi * radius * length + 2.0 * math.pi * radius ** 2
    lbar = 4.0 * vol / surf
    st = sigma_a + sigma_s
    pc, _ = p_collide_finite_cyl(radius, length, st)
    return p_absorb(pc, sigma_a / st, st * lbar) / (sigma_a * lbar), lbar


_CYL_TABLE: dict = {}


def p_collide_vec(shape: str, size: float, sigma_t) -> np.ndarray:
    """Vector version of p_collide. Slab and sphere are closed forms; the
    cylinder uses a log-spaced table of P_c(Sigma R) built once (160-point
    Gauss rule) and interpolated in log-log."""
    st = np.asarray(sigma_t, float)
    if shape == "slab":
        return p_slab(st * size)
    if shape == "sphere":
        a = 2.0 * st * size
        small = a < 1.0e-3
        a_s = np.where(small, 1.0, a)
        full = 1.0 - 2.0 / a_s ** 2 + 2.0 * (a_s + 1.0) * np.exp(-a_s) / a_s ** 2
        return np.where(small, 2.0 * a / 3.0 - a * a / 4.0, full)
    if "tab" not in _CYL_TABLE:
        xs = np.logspace(-8, 4, 241)
        _CYL_TABLE["x"] = xs
        _CYL_TABLE["p"] = np.array([p_cyl(x, 1.0, 160) for x in xs])
    x = st * size
    lp = np.interp(np.log(np.maximum(x, 1e-8)), np.log(_CYL_TABLE["x"]), np.log(_CYL_TABLE["p"]))
    return np.where(x < 1e-8, 2.0 * x, np.exp(lp))


def p_absorb(p_c: float, c_a: float, sigma_t_l: float) -> float:
    """Absorption probability of a neutron that enters the body, with
    isotropic scattering and a flat re-emission closure: a scattered neutron
    is born uniformly inside, escapes with P_esc = P_c / (Sigma_t l) (the
    reciprocity result) and otherwise collides again,
        P_abs = P_c c_a / (1 - (1 - c_a)(1 - P_esc))   (eq-ch26-pabs)."""
    p_esc = p_c / sigma_t_l
    return p_c * c_a / (1.0 - (1.0 - c_a) * (1.0 - p_esc))


def g_factor(p_abs: float, sigma_a: float, shape: str, size: float) -> float:
    """Internal self-shielding factor G = P_abs / (Sigma_a l) (eq-ch26-g)."""
    return p_abs / (sigma_a * mean_chord(shape, size))


def g_from_xs(shape: str, size: float, sigma_a: float, sigma_s: float = 0.0) -> float:
    """G of a body of macroscopic Sigma_a (and Sigma_s) in an isotropic
    incident flux, closed forms plus the flat-source scattering closure."""
    st = sigma_a + sigma_s
    pc = p_collide(shape, size, st)
    pa = p_absorb(pc, sigma_a / st, st * mean_chord(shape, size))
    return g_factor(pa, sigma_a, shape, size)


def g_mc(shape: str, size: float, sigma_a: float, sigma_s: float,
         n: int = 200000, seed: int = 26) -> tuple[float, float]:
    """Monte Carlo G: cosine-law entry, exponential flights, isotropic
    scattering; returns (G, standard error of G). Reference for the closure."""
    rng = np.random.default_rng(seed)
    st = sigma_a + sigma_s
    ca = sigma_a / st
    # entry state
    mu = np.sqrt(rng.random(n))                     # cosine to the inward normal
    phi = 2.0 * math.pi * rng.random(n)
    st_ = np.sqrt(1.0 - mu * mu)
    if shape == "slab":
        pos = np.zeros((n, 3))
        d = np.stack([mu, st_ * np.cos(phi), st_ * np.sin(phi)], axis=1)
    elif shape == "sphere":
        nrm = rng.normal(size=(n, 3))
        nrm /= np.linalg.norm(nrm, axis=1)[:, None]
        pos = size * nrm
        e1 = np.cross(nrm, np.array([0.3, 0.5, 0.8]))
        e1 /= np.linalg.norm(e1, axis=1)[:, None]
        e2 = np.cross(nrm, e1)
        d = (-mu)[:, None] * nrm + (st_ * np.cos(phi))[:, None] * e1 + (st_ * np.sin(phi))[:, None] * e2
    else:
        th = 2.0 * math.pi * rng.random(n)
        nrm = np.stack([np.cos(th), np.sin(th), np.zeros(n)], axis=1)
        pos = size * nrm
        e1 = np.stack([-np.sin(th), np.cos(th), np.zeros(n)], axis=1)
        e2 = np.array([0.0, 0.0, 1.0])[None, :].repeat(n, axis=0)
        d = (-mu)[:, None] * nrm + (st_ * np.cos(phi))[:, None] * e1 + (st_ * np.sin(phi))[:, None] * e2
    alive = np.ones(n, bool)
    absorbed = np.zeros(n, bool)
    for _ in range(400):
        idx = np.nonzero(alive)[0]
        if idx.size == 0:
            break
        s = -np.log(rng.random(idx.size)) / st
        p = pos[idx]
        dd = d[idx]
        dist = _dist_to_surface(shape, size, p, dd)
        out = s >= dist
        alive[idx[out]] = False
        ins = ~out
        j = idx[ins]
        pos[j] = p[ins] + s[ins][:, None] * dd[ins]
        ab = rng.random(j.size) < ca
        absorbed[j[ab]] = True
        alive[j[ab]] = False
        sc = j[~ab]
        c = 2.0 * rng.random(sc.size) - 1.0
        ph = 2.0 * math.pi * rng.random(sc.size)
        sn = np.sqrt(1.0 - c * c)
        d[sc] = np.stack([c, sn * np.cos(ph), sn * np.sin(ph)], axis=1)
    pa = absorbed.mean()
    se = math.sqrt(pa * (1.0 - pa) / n)
    scale = 1.0 / (sigma_a * mean_chord(shape, size))
    return pa * scale, se * scale


def _dist_to_surface(shape, size, p, d):
    if shape == "slab":
        dx = d[:, 0]
        with np.errstate(divide="ignore"):
            dist = np.where(dx > 0, (size - p[:, 0]) / dx, np.where(dx < 0, -p[:, 0] / dx, np.inf))
        return dist
    if shape == "sphere":
        b = np.sum(p * d, axis=1)
        c = np.sum(p * p, axis=1) - size * size
        return -b + np.sqrt(np.maximum(b * b - c, 0.0))
    pt = p[:, :2]
    dt = d[:, :2]
    a = np.sum(dt * dt, axis=1)
    b = np.sum(pt * dt, axis=1)
    c = np.sum(pt * pt, axis=1) - size * size
    with np.errstate(divide="ignore", invalid="ignore"):
        dist = (-b + np.sqrt(np.maximum(b * b - a * c, 0.0))) / a
    return np.where(a > 1e-14, dist, np.inf)


# --------------------------------------------------------------------------
# d: Maxwellian average for a 1/v absorber
# --------------------------------------------------------------------------
def maxwell_density_speed(v, t_k: float):
    """Normalised Maxwell density in speed, n(v)/n: 4 pi v^2 (m/2 pi kT)^1.5 e^..."""
    vt2 = 2.0 * 1.380649e-23 * t_k / 1.67492749804e-27
    v = np.asarray(v, float)
    return 4.0 / math.sqrt(math.pi) * v ** 2 / vt2 ** 1.5 * np.exp(-v * v / vt2)


def mean_v0_over_v(t_k: float, v0: float = 2200.0) -> float:
    """<v0/v> over the density Maxwellian = (2/sqrt(pi)) sqrt(T0/T) with
    T0 defined by k T0 = m v0^2 / 2 (eq-ch26-inv-v)."""
    t0 = 0.5 * 1.67492749804e-27 * v0 ** 2 / 1.380649e-23
    return 2.0 / math.sqrt(math.pi) * math.sqrt(t0 / t_k)


def g_thermal_maxwell(shape: str, size: float, sigma_a0: float, sigma_s: float,
                      t_k: float, n: int = 400, v0: float = 2200.0, ret: float = 0.0) -> float:
    """Thermal self-shielding of a 1/v absorber averaged over the density
    Maxwellian: <G(Sigma_a(v))> with Sigma_a(v) = Sigma_a0 v0/v and constant
    scattering (eq-ch26-gmax). Integration in speed on a Gauss grid.
    With a return number `ret` > 0 the factor 1/(1 + P(v) ret) of eq-ch26-finc
    is taken inside the average: the result is then <G F_inc>."""
    vt = math.sqrt(2.0 * 1.380649e-23 * t_k / 1.67492749804e-27)
    xp, wp = np.polynomial.legendre.leggauss(n)
    vmax = 6.0 * vt
    v = 0.5 * vmax * (xp + 1.0)
    w = 0.5 * vmax * wp * maxwell_density_speed(v, t_k)
    l = mean_chord(shape, size)
    g = np.array([g_from_xs(shape, size, sigma_a0 * v0 / vi, sigma_s) for vi in v])
    if ret:
        g = g / (1.0 + g * sigma_a0 * v0 / v * l * ret)      # P = G Sigma_a l
    return float(np.sum(w * g) / np.sum(w))


# --------------------------------------------------------------------------
# e: a lump in an energy-dependent flux
# --------------------------------------------------------------------------
E_2200 = 0.5 * 1.67492749804e-27 * 2200.0 ** 2 / 1.602176634e-19     # eV, the energy of 2200 m/s


def lump_rate_factor(e, flux_per_ev, sig_c, sig_t, n_atoms: float, shape: str,
                     size: float, e_lo: float, e_hi: float,
                     bg_abs0: float = 0.0, bg_scat: float = 0.0, ret: float = 0.0) -> tuple[float, float]:
    """Per-atom capture rate of the absorber in a lump in an isotropic incident
    flux phi(E) (per eV), thin (unshielded) and shielded:
        thin     = integral phi sigma_c dE
        shielded = integral phi sigma_c G(E) dE
    with G(E) = P_cap(E) / (Sigma_c(E) l), P_cap = P_abs Sigma_c / Sigma_a,total,
    P_abs = P_c c_a / (1 - (1 - c_a)(1 - P_esc))  and  c_a = Sigma_a,total / Sigma_t.
    The body may hold OTHER material: bg_abs0 [1/cm] is their absorption at 2200 m/s
    (continued as 1/v: their own resonances are NOT modelled) and bg_scat [1/cm]
    their scattering (constant). With both zero this is the single-absorber lump.
    `ret` > 0 (thermal part only) multiplies by 1/(1 + P_abs(E) ret), the incident-flux
    factor of eq-ch26-finc, inside the integral.
    Returns (thin, shielded) in 1/s per atom (barn x flux x 1e-24)."""
    e = np.asarray(e, float)
    m = (e >= e_lo) & (e <= e_hi)
    ee, ph, sc, st = e[m], np.asarray(flux_per_ev)[m], np.asarray(sig_c)[m], np.asarray(sig_t)[m]
    st = np.maximum(st, sc)
    big_c = n_atoms * sc * BARN
    bg_a = bg_abs0 * np.sqrt(E_2200 / ee)
    big_t = n_atoms * st * BARN + bg_a + bg_scat
    pcs = p_collide_vec(shape, size, big_t)
    c_abs = (big_c + bg_a) / big_t
    pesc = pcs / np.maximum(big_t * mean_chord(shape, size), 1e-300)
    pabs = pcs * c_abs / (1.0 - (1.0 - c_abs) * (1.0 - pesc))
    pcap = pabs * big_c / np.maximum(big_c + bg_a, 1e-300)
    l = mean_chord(shape, size)
    with np.errstate(divide="ignore", invalid="ignore"):
        g = np.where(big_c > 0, pcap / (big_c * l), 1.0) / (1.0 + pabs * ret)
    thin = float(np.trapezoid(ph * sc, ee)) * BARN
    shd = float(np.trapezoid(ph * sc * g, ee)) * BARN
    return thin, shd


# --------------------------------------------------------------------------
# f: flux depression around a sink in a diffusing medium
# --------------------------------------------------------------------------
def boundary_beta(p_abs: float, d_coef: float) -> float:
    """beta = P / (2 D (2 - P)): d(ln phi)/dr at the surface of a target that
    absorbs a fraction P of the neutrons that reach it (eq-ch26-robin)."""
    return p_abs / (2.0 * d_coef * (2.0 - p_abs))


def depression_sphere(radius: float, p_abs: float, d_coef: float, diff_len: float) -> float:
    """Surface-to-far-field scalar flux ratio phi_s/phi_0 of a sphere in an
    infinite medium: 1 / (1 + beta R L / (R + L)) (eq-ch26-dep-sphere)."""
    beta = boundary_beta(p_abs, d_coef)
    return 1.0 / (1.0 + beta * radius * diff_len / (radius + diff_len))


def depression_cyl(radius: float, p_abs: float, d_coef: float, diff_len: float,
                   shadow: float = 0.0) -> float:
    """Same for an infinite cylinder: 1 / (1 + beta L [K0(R/L) + S] / K1(R/L)),
    S = sum of K0(d_j / L) over the other targets (eq-ch26-dep-cyl,
    eq-ch26-shadow)."""
    beta = boundary_beta(p_abs, d_coef)
    x = radius / diff_len
    return 1.0 / (1.0 + beta * diff_len * (k0(x) + shadow) / k1(x))


def incident_over_surface(p_abs: float) -> float:
    """phi_inc / phi_s = 1 / (1 - P/2): the isotropic-equivalent flux of the
    directions that arrive at the target over the scalar flux (eq-ch26-inc)."""
    return 1.0 / (1.0 - 0.5 * p_abs)


def shadow_matrix(points: np.ndarray, radius: float, diff_len: float) -> np.ndarray:
    """K0 coupling matrix of parallel cylinders at `points` (n x 2): diagonal
    K0(R/L), off diagonal K0(d_ij/L)."""
    n = len(points)
    m = np.zeros((n, n))
    for i in range(n):
        for j in range(n):
            if i == j:
                m[i, j] = k0(radius / diff_len)
            else:
                m[i, j] = k0(np.linalg.norm(points[i] - points[j]) / diff_len)
    return m


# --- the return picture (transport), eq-ch26-finc and eq-ch26-array ---------
def incident_factor(p_abs: float, ret: float) -> float:
    """F_inc = phi_inc / phi_0 = 1/(1 + P r) (eq-ch26-finc). r = w/(1 - w) is the
    mean number of returns of a neutron that leaves the surface, w the probability
    that it returns; a target with P takes P of every return away. Never above 1."""
    return 1.0 / (1.0 + p_abs * ret)


def return_number_diffusion(radius: float, d_coef: float, diff_len: float) -> float:
    """r in the diffusion limit: L K0(R/L)/(4 D K1(R/L)) - 1/2. It is the Robin
    condition written as a return number; it turns NEGATIVE for thin wires
    (R below about 0.09 cm in water), where diffusion does not hold."""
    x = radius / diff_len
    return diff_len * k0(x) / (4.0 * d_coef * k1(x)) - 0.5


def return_pair(radius: float, dist: float, d_coef: float, diff_len: float) -> float:
    """r_ij = R K0(d/L)/(4 D): how much one unit of absorption at the neighbour (at the
    centre distance d >> R) takes from the incident flux here (line sink)."""
    return radius * k0(dist / diff_len) / (4.0 * d_coef)


def solve_incident(points, radius: float, p_abs: float, ret: float, d_coef: float, diff_len: float,
                   absorbs=None) -> np.ndarray:
    """Incident fluxes x_i = phi_inc,i/phi_0 of identical parallel cylinders:
    (1 + P r) x_i + P sum_j r_ij x_j = 1 (eq-ch26-array)."""
    pts = np.asarray(points, float)
    n = len(pts)
    a = np.eye(n) * (1.0 + p_abs * ret)
    for i in range(n):
        for j in range(n):
            if i != j:
                a[i, j] = p_abs * return_pair(radius, float(np.linalg.norm(pts[i] - pts[j])), d_coef, diff_len)
    return np.linalg.solve(a, np.ones(n))


def surface_conductance(p_abs: float, ret: float, ret_diff: float) -> float:
    """Conductance g of a disc in the finite-difference trap (current = g x surface flux)
    that gives the TRANSPORT incident flux for a cylinder in an infinite medium:
    g = P / (4 (1 + P (r - r_diff - 1/2))). With r = r_diff it is the Robin value P/(2(2 - P))."""
    return p_abs / (4.0 * (1.0 + p_abs * (ret - ret_diff - 0.5)))


def _iso(rng, n):
    c = 2.0 * rng.random(n) - 1.0
    ph = 2.0 * math.pi * rng.random(n)
    s = np.sqrt(1.0 - c * c)
    return np.stack([s * np.cos(ph), s * np.sin(ph), c], axis=1)


def _rod_hits(p, d, rods, radius, half):
    """Entry distance into the nearest rod for points outside every rod (inf if none)."""
    a = d[:, 0] ** 2 + d[:, 1] ** 2
    best = np.full(len(p), np.inf)
    with np.errstate(all="ignore"):
        for x0, y0 in rods:
            qx, qy = p[:, 0] - x0, p[:, 1] - y0
            b = qx * d[:, 0] + qy * d[:, 1]
            c = qx * qx + qy * qy - radius ** 2
            root = np.sqrt(np.maximum(b * b - a * c, 0.0))
            hit = (b * b - a * c > 0.0)
            lo = np.where(hit, (-b - root) / a, np.inf)
            hi = np.where(hit, (-b + root) / a, -np.inf)
            if math.isfinite(half):
                z1, z2 = (-half - p[:, 2]) / d[:, 2], (half - p[:, 2]) / d[:, 2]
                lo, hi = np.maximum(lo, np.minimum(z1, z2)), np.minimum(hi, np.maximum(z1, z2))
            s = np.where((hi > lo) & (hi > 1e-9), np.maximum(lo, 0.0), np.inf)
            best = np.minimum(best, s)
    return best


def _rod_exit(p, d, rods, which, radius, half):
    c0 = np.asarray(rods, float)[which]
    qx, qy = p[:, 0] - c0[:, 0], p[:, 1] - c0[:, 1]
    a = d[:, 0] ** 2 + d[:, 1] ** 2
    b = qx * d[:, 0] + qy * d[:, 1]
    c = qx * qx + qy * qy - radius ** 2
    with np.errstate(all="ignore"):
        s = np.where(a > 1e-14, (-b + np.sqrt(np.maximum(b * b - a * c, 0.0))) / a, np.inf)
        if math.isfinite(half):
            s = np.minimum(s, np.where(d[:, 2] > 0, (half - p[:, 2]) / d[:, 2], (-half - p[:, 2]) / d[:, 2]))
    return np.maximum(s, 0.0)


def mc_born_inside(rods, radius: float, height: float, sig_a, sig_s, thermal,
                   d_coef: float, sig_a_water: float, rng, surface: bool = False) -> np.ndarray:
    """Transport Monte Carlo of the REVERSED problem. By reciprocity (Lesson f-single) the
    capture rate of rod 0 over its rate in the undisturbed flux equals the probability
    that a neutron born uniformly and isotropically inside rod 0 is NOT absorbed in any rod.
    sig_a, sig_s: macroscopic cross sections of the rod material, one value per history
    (the energy of the neutron, which stays fixed); thermal: True for histories that walk
    on in the water after leaving (one speed, isotropic scattering, Sigma_tr = 1/(3D)),
    False for resonance neutrons, which leave for good. Returns True per history if it
    survives. height = inf gives infinite rods.
    surface=True starts instead on the side of rod 0, going out with the cosine law: the
    probability of survival is then F_inc alone. For a nearly black rod this is the better
    estimator: 0.4 of the histories count, not one in a hundred. Infinite rods only."""
    sig_a, sig_s = np.asarray(sig_a, float), np.asarray(sig_s, float)
    n = len(sig_a)
    thermal = np.broadcast_to(np.asarray(thermal, bool), (n,)).copy()
    rods = [tuple(r) for r in rods]
    half = 0.5 * height
    st_w = 1.0 / (3.0 * d_coef)
    r = radius * np.sqrt(rng.random(n))
    th = 2.0 * math.pi * rng.random(n)
    z = (rng.random(n) - 0.5) * (height if math.isfinite(height) else 0.0)
    p = np.stack([rods[0][0] + r * np.cos(th), rods[0][1] + r * np.sin(th), z], axis=1)
    d = _iso(rng, n)
    rod = np.zeros(n, int)                      # -1 = in the water
    if surface:
        assert not math.isfinite(height)
        mu, ph = np.sqrt(rng.random(n)), 2.0 * math.pi * rng.random(n)
        s = np.sqrt(1.0 - mu * mu)
        u, v = np.cos(th), np.sin(th)
        p = np.stack([rods[0][0] + radius * (1.0 + 1e-7) * u, rods[0][1] + radius * (1.0 + 1e-7) * v, np.zeros(n)], axis=1)
        d = np.stack([mu * u - s * np.cos(ph) * v, mu * v + s * np.cos(ph) * u, s * np.sin(ph)], axis=1)
        rod[:] = -1
    ids = np.arange(n)
    alive_out = np.zeros(n, bool)
    c = np.asarray(rods, float)
    while len(ids):
        ins = rod >= 0
        s_geo = np.empty(len(ids))
        s_geo[ins] = _rod_exit(p[ins], d[ins], rods, rod[ins], radius, half)
        s_geo[~ins] = _rod_hits(p[~ins], d[~ins], rods, radius, half)
        st = np.where(ins, sig_a[ids] + sig_s[ids], st_w)
        s = -np.log(rng.random(len(ids))) / np.maximum(st, 1e-30)
        cross = s >= s_geo
        p = p + np.where(cross, s_geo + 1e-8, s)[:, None] * d
        keep = np.ones(len(ids), bool)
        leave = cross & ins
        enter = cross & ~ins
        gone = leave & ~thermal[ids]
        alive_out[ids[gone]] = True
        keep[gone] = False
        rod[leave] = -1
        if enter.any():
            dist = (p[enter][:, None, 0] - c[None, :, 0]) ** 2 + (p[enter][:, None, 1] - c[None, :, 1]) ** 2
            rod[enter] = np.argmin(dist, axis=1)
        col = ~cross
        sa_here = np.where(ins, sig_a[ids], sig_a_water)
        ab = col & (rng.random(len(ids)) * st < sa_here)
        alive_out[ids[ab & ~ins]] = True        # absorbed in the water: survives the targets
        keep[ab] = False
        sc = col & ~ab
        d[sc] = _iso(rng, int(sc.sum()))
        p, d, rod, ids = p[keep], d[keep], rod[keep], ids[keep]
    return alive_out


def _chord_in(p, d, radius):
    """(entry, exit) distances of infinite lines from p along d through the cylinder of this
    radius about the axis; entry = exit = inf if the line misses it."""
    a = d[:, 0] ** 2 + d[:, 1] ** 2
    b = p[:, 0] * d[:, 0] + p[:, 1] * d[:, 1]
    q = b * b - a * (p[:, 0] ** 2 + p[:, 1] ** 2 - radius ** 2)
    root = np.sqrt(np.maximum(q, 0.0))
    with np.errstate(all="ignore"):
        lo, hi = (-b - root) / a, (-b + root) / a
    miss = (q <= 0.0) | (hi <= 0.0) | (a < 1e-14)
    return np.where(miss, np.inf, np.maximum(lo, 0.0)), np.where(miss, np.inf, hi)


def mc_wall(radius: float, r_in: float, r_out: float, sig_a: float, sig_wall: float,
            d_coef: float, sig_a_water: float, n: int, rng) -> dict:
    """What an absorbing wall (r_in to r_out) around a long target takes from the target's
    captures. Reversed histories with weights: born uniformly in the target, straight paths
    in target and wall (their scattering is left out), isotropic walk in the water outside.
    first: only the first crossing of the wall is counted; all: every crossing."""
    st_w = 1.0 / (3.0 * d_coef)
    r = radius * np.sqrt(rng.random(n))
    p = np.stack([r, np.zeros(n), np.zeros(n)], axis=1)
    d = _iso(rng, n)
    ex = [_chord_in(p, d, x)[1] for x in (radius, r_in, r_out)]
    wt = np.exp(-sig_a * ex[0])                       # survival in the target
    first = np.exp(-sig_wall * (ex[2] - ex[1]))       # survival in the wall, first crossing
    wall = first.copy()
    p = p + (ex[2] * (1.0 + 1e-9))[:, None] * d
    sums = np.zeros(3)
    while len(p):
        x = -np.log(rng.random(len(p))) / st_w
        lo, hi = _chord_in(p, d, r_out)
        hit = x >= lo
        gone = ~hit & (rng.random(len(p)) * st_w < sig_a_water)
        sums += [wt[gone].sum(), (wt * first)[gone].sum(), (wt * wall)[gone].sum()]
        if hit.any():
            path = hi[hit] - lo[hit]
            a0, a1 = _chord_in(p[hit], d[hit], r_in)
            b0, b1 = _chord_in(p[hit], d[hit], radius)
            inner, body = np.zeros(len(path)), np.zeros(len(path))
            m0, m1 = np.isfinite(a0), np.isfinite(b0)
            inner[m0], body[m1] = a1[m0] - a0[m0], b1[m1] - b0[m1]
            wall[hit] *= np.exp(-sig_wall * (path - inner))
            wt[hit] *= np.exp(-sig_a * body)
            p[hit] = p[hit] + (hi[hit] * (1.0 + 1e-9))[:, None] * d[hit]
        sc = ~hit & ~gone
        p[sc] = p[sc] + x[sc][:, None] * d[sc]
        d[sc] = _iso(rng, int(sc.sum()))
        keep = ~gone
        p, d, wt, first, wall = p[keep], d[keep], wt[keep], first[keep], wall[keep]
    return dict(first=1.0 - sums[1] / sums[0], all=1.0 - sums[2] / sums[0])


def mc_shadow(radius: float, centres, d_coef: float, sig_a_water: float, n: int, rng) -> tuple[float, np.ndarray]:
    """Shadow of black rods on a black rod of the same radius at the origin, infinite water.
    Histories leave the side of the rod at the origin (cosine law) and walk in water alone;
    one that comes back is lost. Of the survivors, `touched[k]` tells whether the path went
    through the place of rod k: with a black rod there it would have been lost too. Returns
    (F_inc of the single rod, touched as a survivors x centres array): the change of F_inc
    by a neighbour is minus the mean of its column. One run gives all distances."""
    st_w = 1.0 / (3.0 * d_coef)
    c = np.asarray(centres, float)
    mu, ph = np.sqrt(rng.random(n)), 2.0 * math.pi * rng.random(n)
    s = np.sqrt(1.0 - mu * mu)
    th = 2.0 * math.pi * rng.random(n)
    u, v = np.cos(th), np.sin(th)
    p = np.stack([radius * (1.0 + 1e-9) * u, radius * (1.0 + 1e-9) * v], axis=1)
    d = np.stack([mu * u - s * np.cos(ph) * v, mu * v + s * np.cos(ph) * u, s * np.sin(ph)], axis=1)
    touched = np.zeros((n, len(c)), bool)
    done = []
    while len(p):
        x = -np.log(rng.random(len(p))) / st_w
        a = d[:, 0] ** 2 + d[:, 1] ** 2
        dead = np.zeros(len(p), bool)
        for k in range(-1, len(c)):
            qx, qy = (p[:, 0], p[:, 1]) if k < 0 else (p[:, 0] - c[k, 0], p[:, 1] - c[k, 1])
            b = qx * d[:, 0] + qy * d[:, 1]
            q = qx * qx + qy * qy - radius ** 2
            disc = b * b - a * q
            m = (disc > 0.0) & (b < 0.0)                  # ahead of the neutron
            hit = m.copy()
            hit[m] = (-b[m] - np.sqrt(disc[m])) < x[m] * a[m]
            if k < 0:
                dead = hit
            else:
                touched[:, k] |= hit | (q < 0.0)
        ab = ~dead & (rng.random(len(p)) * st_w < sig_a_water)
        done.append(touched[ab])
        keep = ~dead & ~ab
        p = p[keep] + x[keep][:, None] * d[keep][:, :2]
        touched = touched[keep]
        d = _iso(rng, len(p))
    got = np.concatenate(done)
    return len(got) / n, got


def axis_flux(tau_r: float) -> float:
    """Uncollided flux on the axis of a long cylinder in an isotropic flux, over the flux at
    the surface; tau_r = Sigma_t R. Paths R/sin(alpha), weight sin(alpha) d(alpha)."""
    a = (np.arange(4000) + 0.5) * (0.5 * math.pi / 4000)
    return float(np.sum(np.sin(a) * np.exp(-tau_r / np.sin(a))) * (0.5 * math.pi / 4000))


def return_number_mc(radius: float, d_coef: float, sig_a_water: float, n: int, rng) -> tuple[float, float]:
    """(r, standard error): cosine-law start on the surface of an infinite cylinder in water,
    w = probability of coming back to the surface at least once, r = w/(1 - w)."""
    st_w = 1.0 / (3.0 * d_coef)
    mu, ph = np.sqrt(rng.random(n)), 2.0 * math.pi * rng.random(n)
    s = np.sqrt(1.0 - mu * mu)
    p = np.zeros((n, 3))
    p[:, 0] = radius * (1.0 + 1e-9)
    d = np.stack([mu, s * np.cos(ph), s * np.sin(ph)], axis=1)
    back = 0
    while len(p):
        x = -np.log(rng.random(len(p))) / st_w
        hit = _rod_hits(p, d, [(0.0, 0.0)], radius, math.inf)
        ret = x >= hit
        back += int(ret.sum())
        p = p + x[:, None] * d
        keep = ~ret & (rng.random(len(p)) * st_w >= sig_a_water)
        p = p[keep]
        d = _iso(rng, len(p))
    w = back / n
    return w / (1.0 - w), math.sqrt(w * (1.0 - w) / n) / (1.0 - w) ** 2


def solve_array(points, radius: float, p_abs: float, d_coef: float, diff_len: float):
    """Far-field-normalised surface fluxes of n identical cylinders in an
    infinite medium from the linear system
        K1/L c_i + beta [phi0 + sum_j K0_ij c_j] ... (eq-ch26-array).
    Returns phi_s,i / phi_0 for every target."""
    pts = np.asarray(points, float)
    beta = boundary_beta(p_abs, d_coef)
    x = radius / diff_len
    k = shadow_matrix(pts, radius, diff_len)
    n = len(pts)
    a = (k1(x) / diff_len) * np.eye(n) + beta * k
    c = np.linalg.solve(a, -beta * np.ones(n))
    return 1.0 + k @ c


# --------------------------------------------------------------------------
# f: the trap, 2-D finite differences with absorbing discs (Robin boundary)
# --------------------------------------------------------------------------
def trap_unperturbed(r, radius_trap: float, diff_len: float, phi_edge: float, phi_part: float):
    """Disc-trap thermal flux without targets: phi_p + (phi_e - phi_p)
    I0(r/L)/I0(R/L) (eq-ch26-trap-i0), phi_p the source-driven part."""
    r = np.asarray(r, float)
    return phi_part + (phi_edge - phi_part) * i0(r / diff_len) / i0(radius_trap / diff_len)


def fd_trap(width: float, height: float, h: float, d_coef: float, sigma_a: float,
            source: float, phi_edge: float, targets=(), robin_g: float = 0.0):
    """Thermal diffusion  -D lap(phi) + Sigma_a phi = S  on the rectangle
    width x height (cell-centred mesh h, Dirichlet phi_edge on the outer
    boundary). `targets` = list of (x, y, radius, g) with g the surface
    conductance P/(2(2-P)) (cm-flux units): cells inside a disc are removed
    and their faces get the series conductance
        j = phi_cell g / (1 + g h / (2 D))   (eq-ch26-fd-face),
    scaled so that the total sink perimeter is 2 pi R. Returns (x, y, phi,
    absorbed per target)."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spl
    nx, ny = int(round(width / h)), int(round(height / h))
    x = (np.arange(nx) + 0.5) * h
    y = (np.arange(ny) + 0.5) * h
    xx, yy = np.meshgrid(x, y, indexing="ij")
    hole = np.full((nx, ny), -1, int)
    for t, (tx, ty, tr, tg) in enumerate(targets):
        inside = (xx - tx) ** 2 + (yy - ty) ** 2 <= tr ** 2
        hole[inside & (hole < 0)] = t
    idx = -np.ones((nx, ny), int)
    cnt = 0
    for i in range(nx):
        for j in range(ny):
            if hole[i, j] < 0:
                idx[i, j] = cnt
                cnt += 1
    # stair-step perimeter per target
    stair = [0] * len(targets)
    for i in range(nx):
        for j in range(ny):
            if hole[i, j] >= 0:
                for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                    a, b = i + di, j + dj
                    if 0 <= a < nx and 0 <= b < ny and hole[a, b] < 0:
                        stair[hole[i, j]] += 1
    rows, cols, vals = [], [], []
    rhs = np.zeros(cnt)
    sink_cells: list[list[tuple[int, float]]] = [[] for _ in targets]
    dd = d_coef / h ** 2
    for i in range(nx):
        for j in range(ny):
            k = idx[i, j]
            if k < 0:
                continue
            diag = sigma_a
            rhs[k] = source
            for di, dj in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                a, b = i + di, j + dj
                if a < 0 or a >= nx or b < 0 or b >= ny:
                    diag += 2.0 * dd          # Dirichlet at the face, half cell
                    rhs[k] += 2.0 * dd * phi_edge
                elif hole[a, b] >= 0:
                    t = hole[a, b]
                    g = targets[t][3]
                    scale = 2.0 * math.pi * targets[t][2] / (stair[t] * h) if stair[t] else 1.0
                    cond = g * scale / (1.0 + g * scale * h / (2.0 * d_coef)) / h
                    diag += cond
                    sink_cells[t].append((k, cond * h * h))
                else:
                    diag += dd
                    rows.append(k)
                    cols.append(idx[a, b])
                    vals.append(-dd)
            rows.append(k)
            cols.append(k)
            vals.append(diag)
    a_mat = sp.csr_matrix((vals, (rows, cols)), shape=(cnt, cnt))
    phi_vec = spl.spsolve(a_mat.tocsc(), rhs)
    phi = np.full((nx, ny), np.nan)
    for i in range(nx):
        for j in range(ny):
            if idx[i, j] >= 0:
                phi[i, j] = phi_vec[idx[i, j]]
    absorbed = [sum(w * phi_vec[k] for k, w in cells) for cells in sink_cells]
    return x, y, phi, absorbed


# --------------------------------------------------------------------------
# g: pneumatic irradiation
# --------------------------------------------------------------------------
def decay_const(half_life_s: float) -> float:
    return math.log(2.0) / half_life_s


def delivered_fraction(lam: float, t_in: float, t_irr: float, t_out: float,
                       ramp: float = 1.0) -> float:
    """Activity at delivery per unit saturation activity for one shot:
    a flux ramp-in of mean fraction `ramp` during t_in, full flux for t_irr,
    then decay during t_out (eq-ch26-shot):
        (1 - e^{-lam t_irr}) e^{-lam t_out}  plus the ramp part
        ramp (1 - e^{-lam t_in}) e^{-lam (t_irr + t_out)}."""
    full = (1.0 - math.exp(-lam * t_irr)) * math.exp(-lam * t_out)
    pre = ramp * (1.0 - math.exp(-lam * t_in)) * math.exp(-lam * (t_irr + t_out))
    return full + pre


def activity_after(rate: float, lam: float, t: float) -> float:
    """Activity (Bq) after time t of constant production rate (atoms/s)
    without burnout: R (1 - e^{-lam t}); Chapter 25 owns burnout."""
    return rate * (1.0 - math.exp(-lam * t))
