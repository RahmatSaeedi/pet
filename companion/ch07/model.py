"""Chapter 7 model: one-speed (one-group) neutron diffusion.

Pure functions: diffusion parameters from cross sections, infinite-medium
kernels, albedo, bare-reactor buckling and flux shapes, the one-group
critical equation, a cell-centred finite-difference (finite-volume)
diffusion solver for slab, cylinder and sphere, and power iteration with an
optional Wielandt shift. Units: cm, cm^-1, s. Programs read inputs from the
data files and print; tests check these functions by hand.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import brentq
from scipy.special import j0, j1

J0_ZERO = 2.404825557695773      # first zero of the Bessel function J0
MILNE = 0.7104460895             # exact Milne-problem extrapolation coefficient
#   (one-speed, isotropic scattering, c = 1; d = 0.7104 lambda_tr). The
#   chapter's S_N program recomputes it (lesson e-vacuum); Lamarsh Eq. 5.21
#   quotes 0.71.


# ------------------------------------------------------------ parameters

def maxwell_factor() -> float:
    """Average of a 1/v cross section over a Maxwellian flux divided by its
    value at the most probable speed: sqrt(pi)/2 = 0.886."""
    return math.sqrt(math.pi) / 2.0


def mu_bar(mass_number: float) -> float:
    """Mean cosine of the lab scattering angle for elastic, CM-isotropic
    scattering on a free nucleus of mass number A: 2/(3A)."""
    return 2.0 / (3.0 * mass_number)


def sigma_tr(n_b: float, sigma_s_b: float, sigma_a_b: float,
             mass_number: float) -> float:
    """Macroscopic transport cross section (cm^-1) of one nuclide or
    molecule: N (sigma_a + sigma_s (1 - mu_bar)); N in 1e24 per cm3."""
    return n_b * (sigma_a_b + sigma_s_b * (1.0 - mu_bar(mass_number)))


def diffusion_coefficient(s_tr: float) -> float:
    """D = 1/(3 Sigma_tr) (Fick's law from P1)."""
    return 1.0 / (3.0 * s_tr)


def diffusion_length(d: float, s_a: float) -> float:
    return math.sqrt(d / s_a)


def scale_density(d0: float, s_a0: float, rho0: float, rho: float):
    """D ~ 1/rho, Sigma_a ~ rho, so L ~ 1/rho (Lamarsh Sec. 5.9)."""
    d = d0 * rho0 / rho
    s_a = s_a0 * rho / rho0
    return d, s_a, math.sqrt(d / s_a)


def extrapolation_distance(d: float, coeff: float = MILNE) -> float:
    """d_ex = coeff * lambda_tr = 3 coeff D (0.7104 exact Milne; 2/3 Marshak)."""
    return 3.0 * coeff * d


# ------------------------------------------------------------ kernels

def plane_source_flux(x, s: float, d: float, ell: float):
    """Infinite medium, plane source S (n/cm2 s): S L/(2D) exp(-|x|/L)."""
    return s * ell / (2.0 * d) * np.exp(-np.abs(x) / ell)


def point_source_flux(r, s: float, d: float, ell: float):
    """Infinite medium, point source S (n/s): S exp(-r/L)/(4 pi D r)."""
    r = np.asarray(r, dtype=float)
    return s * np.exp(-r / ell) / (4.0 * math.pi * d * r)


def absorbed_beyond(r: float, ell: float) -> float:
    """Fraction of point-source neutrons absorbed beyond radius r:
    (1 + r/L) exp(-r/L)."""
    return (1.0 + r / ell) * math.exp(-r / ell)


def radius_containing(fraction: float, ell: float) -> float:
    """Radius inside which `fraction` of the point-source neutrons are
    absorbed (solves 1 - (1 + x) e^-x = fraction for x = r/L)."""
    x = brentq(lambda u: 1.0 - (1.0 + u) * math.exp(-u) - fraction, 1e-12, 200.0)
    return x * ell


def mean_square_distance(ell: float) -> float:
    """<r^2> from birth to absorption in an infinite medium: 6 L^2."""
    return 6.0 * ell * ell


# ------------------------------------------------------------ albedo

def albedo_slab(d: float, ell: float, thickness: float | None = None) -> float:
    """Albedo J-/J+ of a non-multiplying slab with zero flux at its far
    (extrapolated) face; thickness None = semi-infinite:
    (1 - 2(D/L) coth(a/L)) / (1 + 2(D/L) coth(a/L))."""
    coth = 1.0 if thickness is None else 1.0 / math.tanh(thickness / ell)
    g = 2.0 * d / ell * coth
    return (1.0 - g) / (1.0 + g)


def albedo_physical(d: float, ell: float, thickness: float) -> float:
    """Albedo of a slab of PHYSICAL thickness with vacuum behind it: the
    zero-flux face is moved out by the extrapolation distance."""
    return albedo_slab(d, ell, thickness + extrapolation_distance(d))


def albedo_to_ratio(alpha: float) -> float:
    """Boundary condition J_net/phi = (1 - alpha)/(2 (1 + alpha)) for a
    surface whose return ratio is alpha (P1 partial currents)."""
    return (1.0 - alpha) / (2.0 * (1.0 + alpha))


# ------------------------------------------------------------ bare reactors

def buckling(geometry: str, *dims: float) -> float:
    """Geometric buckling of a bare reactor; dims are EXTRAPOLATED sizes:
    slab (a), sphere (R), cylinder (R) infinite, fcyl (R, H), box (a, b, c)."""
    if geometry == "slab":
        return (math.pi / dims[0]) ** 2
    if geometry == "sphere":
        return (math.pi / dims[0]) ** 2
    if geometry == "cylinder":
        return (J0_ZERO / dims[0]) ** 2
    if geometry == "fcyl":
        r, h = dims
        return (J0_ZERO / r) ** 2 + (math.pi / h) ** 2
    if geometry == "box":
        return sum((math.pi / x) ** 2 for x in dims)
    raise ValueError(geometry)


def critical_size(geometry: str, b2: float) -> float:
    """Extrapolated critical size for buckling B^2: slab thickness, sphere or
    infinite-cylinder radius, cube side."""
    b = math.sqrt(b2)
    return {"slab": math.pi / b, "sphere": math.pi / b,
            "cylinder": J0_ZERO / b, "cube": math.pi * math.sqrt(3.0) / b}[geometry]


def min_volume_cylinder(b2: float):
    """Finite cylinder of least volume for a given buckling (extrapolated
    sizes): (J0/R)^2 = 2B^2/3 and (pi/H)^2 = B^2/3 => H/R = 1.847."""
    r = J0_ZERO / math.sqrt(2.0 * b2 / 3.0)
    h = math.pi / math.sqrt(b2 / 3.0)
    return r, h


def peak_to_average(geometry: str) -> float:
    """phi_max/phi_avg of a bare reactor when the extrapolation distance is
    neglected (Lamarsh Table 6.2)."""
    cyl = J0_ZERO / (2.0 * j1(J0_ZERO))
    return {"slab": math.pi / 2.0, "sphere": math.pi ** 2 / 3.0,
            "cylinder": cyl, "fcyl": cyl * math.pi / 2.0,
            "box": (math.pi / 2.0) ** 3}[geometry]


def fcyl_average_factors(r: float, h: float, d: float):
    """Average of the bare finite-cylinder flux over the PHYSICAL volume
    (radius r, height h) divided by the centre flux, when the flux vanishes
    at the extrapolated surfaces r + d and h + 2d. Returns (radial, axial)."""
    rt, ht = r + d, h + 2.0 * d
    x = J0_ZERO * r / rt
    radial = 2.0 * j1(x) / x
    y = math.pi * h / (2.0 * ht)
    axial = math.sin(y) / y
    return radial, axial


def slab_average_factor(a: float, d: float) -> float:
    """Average over the physical slab thickness a of cos(pi x / (a + 2d))."""
    y = math.pi * a / (2.0 * (a + 2.0 * d))
    return math.sin(y) / y


def sphere_average_factor(r: float, d: float) -> float:
    """Average over the physical sphere of sin(pi r'/R~)/(pi r'/R~), R~ = r + d."""
    y = math.pi * r / (r + d)
    return 3.0 * (math.sin(y) - y * math.cos(y)) / y ** 3


def k_one_group(nu_sf: float, s_a: float, d: float, b2: float) -> float:
    """k = nu Sigma_f / (Sigma_a + D B^2)."""
    return nu_sf / (s_a + d * b2)


def non_leakage(ell2: float, b2: float) -> float:
    """P_NL = 1/(1 + L^2 B^2)."""
    return 1.0 / (1.0 + ell2 * b2)


def material_buckling(kinf: float, m2: float) -> float:
    """B_m^2 = (k_inf - 1)/M^2."""
    return (kinf - 1.0) / m2


def kinf_needed(b2: float, m2: float) -> float:
    """k_inf that makes a bare reactor of buckling B^2 critical."""
    return 1.0 + m2 * b2


def reflected_slab_k(nu_sf: float, s_a: float, d_c: float, half: float,
                     d_r: float, ell_r: float, refl: float) -> float:
    """One-group k of a symmetric slab: core half-thickness `half`, reflector
    of thickness `refl` (to its extrapolated outer face) on each side.
    Criticality: D_c B tan(B half) = (D_r/L_r) coth(refl/L_r) with
    B^2 = (nu Sigma_f/k - Sigma_a)/D_c. Requires B real (k < k_inf)."""
    rhs = d_r / ell_r / math.tanh(refl / ell_r)

    def g(b):
        return d_c * b * math.tan(b * half) - rhs
    b = brentq(g, 1e-12, (math.pi / 2.0 - 1e-12) / half)
    return nu_sf / (s_a + d_c * b * b)


# ------------------------------------------------------------ FD diffusion

class Mesh:
    """Cell-centred 1-D mesh in slab ('slab'), cylinder ('cyl') or sphere
    ('sph') geometry. regions: list of (width_cm, n_cells, material) where a
    material is a dict with D, sa, and optionally nusf and s (source)."""

    def __init__(self, geometry: str, regions):
        if geometry not in ("slab", "cyl", "sph"):
            raise ValueError(geometry)
        self.geometry = geometry
        edges = [0.0]
        mats = []
        for width, n, mat in regions:
            h = width / n
            for _ in range(n):
                edges.append(edges[-1] + h)
                mats.append(mat)
        self.edges = np.array(edges)
        self.x = 0.5 * (self.edges[1:] + self.edges[:-1])
        self.h = np.diff(self.edges)
        self.n = len(self.h)
        self.D = np.array([m["D"] for m in mats], dtype=float)
        self.sa = np.array([m["sa"] for m in mats], dtype=float)
        self.nusf = np.array([m.get("nusf", 0.0) for m in mats], dtype=float)
        self.s = np.array([m.get("s", 0.0) for m in mats], dtype=float)

    def area(self, r):
        r = np.asarray(r, dtype=float)
        if self.geometry == "slab":
            return np.ones_like(r)
        if self.geometry == "cyl":
            return 2.0 * math.pi * r
        return 4.0 * math.pi * r * r

    def volumes(self):
        a, b = self.edges[:-1], self.edges[1:]
        if self.geometry == "slab":
            return b - a
        if self.geometry == "cyl":
            return math.pi * (b * b - a * a)
        return 4.0 / 3.0 * math.pi * (b ** 3 - a ** 3)


def _boundary_coupling(d: float, h: float, bc) -> float:
    """Coefficient c of the boundary leakage J = c * phi_cell (per unit area)
    for a half cell of width h/2 next to the surface.
    'zero': phi = 0 on the surface; 'marshak': J = phi_s/2;
    ('albedo', a): J = phi_s (1 - a)/(2 (1 + a)); 'reflect': J = 0."""
    if bc == "reflect":
        return 0.0
    if bc == "zero":
        return 2.0 * d / h
    if bc == "marshak":
        gamma = 0.5
    elif isinstance(bc, tuple) and bc[0] == "albedo":
        gamma = albedo_to_ratio(bc[1])
        if gamma == 0.0:
            return 0.0
    else:
        raise ValueError(bc)
    return 1.0 / (h / (2.0 * d) + 1.0 / gamma)


def loss_matrix(mesh: Mesh, bc_left="reflect", bc_right="zero"):
    """Tridiagonal loss operator M (leakage + absorption, integrated over
    each cell volume): returns (lower, diag, upper). In cylinder and sphere
    the left edge is the centre (area 0)."""
    n = mesh.n
    vol = mesh.volumes()
    lo, di, up = np.zeros(n), mesh.sa * vol, np.zeros(n)
    for i in range(n - 1):
        # harmonic coupling across face i+1/2 (continuity of phi and J)
        c = 2.0 * mesh.D[i] * mesh.D[i + 1] / (mesh.D[i] * mesh.h[i + 1]
                                               + mesh.D[i + 1] * mesh.h[i])
        a = c * mesh.area(mesh.edges[i + 1])
        di[i] += a
        di[i + 1] += a
        up[i] = -a
        lo[i + 1] = -a
    a_r = mesh.area(mesh.edges[-1])
    di[-1] += _boundary_coupling(mesh.D[-1], mesh.h[-1], bc_right) * a_r
    a_l = mesh.area(mesh.edges[0])
    if a_l > 0:
        di[0] += _boundary_coupling(mesh.D[0], mesh.h[0], bc_left) * a_l
    return lo, di, up


def thomas(lo, di, up, rhs):
    """Solve a tridiagonal system (Thomas algorithm, no pivoting)."""
    n = len(di)
    c = np.zeros(n)
    d = np.zeros(n)
    c[0] = up[0] / di[0]
    d[0] = rhs[0] / di[0]
    for i in range(1, n):
        den = di[i] - lo[i] * c[i - 1]
        c[i] = up[i] / den if i < n - 1 else 0.0
        d[i] = (rhs[i] - lo[i] * d[i - 1]) / den
    x = np.zeros(n)
    x[-1] = d[-1]
    for i in range(n - 2, -1, -1):
        x[i] = d[i] - c[i] * x[i + 1]
    return x


def solve_fixed_source(mesh: Mesh, bc_left="reflect", bc_right="zero"):
    """Steady source problem M phi = S V; returns cell-average fluxes."""
    lo, di, up = loss_matrix(mesh, bc_left, bc_right)
    return thomas(lo, di, up, mesh.s * mesh.volumes())


def face_current(mesh: Mesh, phi, i: int) -> float:
    """Net current (per unit area) through the face between cells i, i+1."""
    c = 2.0 * mesh.D[i] * mesh.D[i + 1] / (mesh.D[i] * mesh.h[i + 1]
                                           + mesh.D[i + 1] * mesh.h[i])
    return c * (phi[i] - phi[i + 1])


def boundary_current(mesh: Mesh, phi, bc_right="zero") -> float:
    """Net outward current (per unit area) at the right surface."""
    return _boundary_coupling(mesh.D[-1], mesh.h[-1], bc_right) * phi[-1]


def power_iteration(mesh: Mesh, bc_left="reflect", bc_right="zero",
                    tol_k=1e-8, tol_s=1e-7, max_it=20000, shift=None,
                    phi0=None):
    """Fission-source (power) iteration for M phi = (1/k) F phi.
    shift: Wielandt estimate k_s > k (solve (M - F/k_s) phi' = F phi).
    Returns dict(k, phi, it, k_hist, err_hist)."""
    lo, di, up = loss_matrix(mesh, bc_left, bc_right)
    f = mesh.nusf * mesh.volumes()
    mu = 0.0 if shift is None else 1.0 / shift
    d2 = di - mu * f
    phi = np.ones(mesh.n) if phi0 is None else np.array(phi0, dtype=float)
    k = 1.0
    src = f * phi
    src /= src.sum()
    k_hist, e_hist = [], []
    for it in range(1, max_it + 1):
        new = thomas(lo, d2, up, src)
        s_new = f * new
        gamma = s_new.sum()               # eigenvalue of (M - mu F)^-1 F
        k_new = 1.0 / (1.0 / gamma + mu)
        s_new /= gamma
        err = np.max(np.abs(s_new - src)) / np.max(np.abs(s_new))
        k_hist.append(k_new)
        e_hist.append(err)
        conv = abs(k_new - k) < tol_k and err < tol_s
        k, src, phi = k_new, s_new, new
        if conv:
            break
    return {"k": k, "phi": phi / np.max(phi), "it": it,
            "k_hist": np.array(k_hist), "err_hist": np.array(e_hist)}


def slab_mode_k(nu_sf: float, s_a: float, d: float, a_ext: float, n: int) -> float:
    """k of the n-th mode of a bare slab (extrapolated thickness a_ext)."""
    return nu_sf / (s_a + d * (n * math.pi / a_ext) ** 2)


def order_of_accuracy(h, err):
    """Least-squares slope of log(err) against log(h)."""
    return float(np.polyfit(np.log(h), np.log(err), 1)[0])


def richardson(k_h: float, k_h2: float, p: float = 2.0) -> float:
    """Richardson extrapolation from meshes h and h/2 with order p."""
    return k_h2 + (k_h2 - k_h) / (2.0 ** p - 1.0)
