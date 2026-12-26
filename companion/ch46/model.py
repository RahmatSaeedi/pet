"""Chapter 46 model: pool structures, shielding concrete, thermal and radiation
effects.  Everything is a teaching calculation; no allowable stress, no
temperature limit and no adequacy criterion is stored or tested here.

Units are SI inside the functions (m, kg, s, Pa, K, W) unless a name says
otherwise (cm for photon coefficients, MeV for photon energy).
"""
from __future__ import annotations

import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
from homayoun import data  # noqa: E402

MEV_J = 1.602176634e-13       # J per MeV (exact, SI 2019)
RHO_W = 1000.0                # kg/m3, water (book datum used by Ch 2, 20)


def g_n() -> float:
    return float(data.nuclear()["civil46"]["g_n"]["value"])


# ----------------------------------------------------------------- hydrostatics
def p_hydro(z_below_surface: float, rho: float = RHO_W) -> float:
    """Gauge pressure (Pa) at depth z below the free surface."""
    return rho * g_n() * z_below_surface


def force_per_width(h: float, rho: float = RHO_W) -> float:
    """Resultant of the triangular load on a wall of water depth h, N per m of wall."""
    return 0.5 * rho * g_n() * h ** 2


def moment_per_width(h: float, rho: float = RHO_W) -> float:
    """Moment about the base of the wall, N m per m: rho g h^3 / 6."""
    return rho * g_n() * h ** 3 / 6.0


def cantilever_stress(h: float, t: float, rho: float = RHO_W) -> float:
    """Extreme-fibre stress sigma = 6 M / t^2 of an uncracked cantilever wall (Pa)."""
    return 6.0 * moment_per_width(h, rho) / t ** 2


# ------------------------------------------------------------ liner mismatch
def liner_mismatch_stress(E_l, nu_l, a_l, a_c, dT) -> float:
    """Biaxial stress in a liner fully restrained by a concrete that moves
    freely with a_c while the liner would move with a_l, over a change dT."""
    return E_l / (1.0 - nu_l) * (a_l - a_c) * dT


def liner_free_biaxial(E_l, nu_l, a_l, dT) -> float:
    """Biaxial stress in a plate with no free expansion at all."""
    return E_l / (1.0 - nu_l) * a_l * dT


def buckling_strain(t: float, b: float, nu: float) -> float:
    """Held strain at which a flat strip (two clamped edges, distance b) buckles when the
    SAME strain is held in both directions.  Stress against stress:
    E eps/(1-nu) = pi^2 E/(3(1-nu^2)) (t/b)^2, so eps = pi^2/(3(1+nu)) (t/b)^2."""
    return math.pi ** 2 / (3.0 * (1.0 + nu)) * (t / b) ** 2


def buckling_spacing(t: float, eps: float, nu: float) -> float:
    """Clamped width b at which `eps`, held in both directions, reaches buckling_strain."""
    return math.pi * t / math.sqrt(3.0 * (1.0 + nu) * eps)


# ------------------------------------------------------------------- Housner
def k_n(n: int, L: float) -> float:
    return (2 * n - 1) * math.pi / (2.0 * L)


def mass_impulsive_ratio_series(L: float, h: float, nterm: int = 20000) -> float:
    """M_i/M = 1 - sum_n 2 tanh(k_n h) / (L^2 k_n^3 h), exact potential-flow series."""
    s = 0.0
    for n in range(1, nterm + 1):
        k = k_n(n, L)
        s += 2.0 * math.tanh(k * h) / (L ** 2 * k ** 3 * h)
    return 1.0 - s


def mass_mode_ratio(n: int, L: float, h: float) -> float:
    """m_n/M of sloshing mode n: 2 tanh(k_n h)/(L^2 k_n^3 h)."""
    k = k_n(n, L)
    return 2.0 * math.tanh(k * h) / (L ** 2 * k ** 3 * h)


def omega_mode(n: int, L: float, h: float) -> float:
    k = k_n(n, L)
    return math.sqrt(g_n() * k * math.tanh(k * h))


def period_mode(n: int, L: float, h: float) -> float:
    return 2.0 * math.pi / omega_mode(n, L, h)


def gamma_mode(n: int, L: float, h: float) -> float:
    """Participation of mode n in  eta_n'' + w_n^2 eta_n = -Gamma_n a."""
    k = k_n(n, L)
    return 2.0 * math.tanh(k * h) / (L * k)


def eta_wall_max(L: float, sa_over_g: float) -> float:
    """Peak first-mode surface rise at the wall: (8 L / pi^2) Sa/g."""
    return 8.0 * L / math.pi ** 2 * sa_over_g


def p_imp_profile(z_prime: float, L: float, h: float, a: float, rho: float = RHO_W,
                  nterm: int = 20000) -> float:
    """Impulsive wall pressure (Pa, magnitude) at height z' above the bottom."""
    s = 0.0
    for n in range(1, nterm + 1):
        k = k_n(n, L)
        s += 2.0 / (L * k ** 2) * (1.0 - math.cosh(k * z_prime) / math.cosh(k * h)
                                    if k * h < 300 else 1.0 - math.exp(k * (z_prime - h)))
    return rho * a * s


def impulsive_wall_force(L: float, h: float, a: float, rho: float = RHO_W,
                         nterm: int = 20000) -> float:
    """Force on ONE wall per unit width from the impulsive pressure (N/m)."""
    s = 0.0
    for n in range(1, nterm + 1):
        k = k_n(n, L)
        s += 2.0 / (L * k ** 2) * (h - math.tanh(k * h) / k)
    return rho * a * s


def impulsive_wall_moment(L: float, h: float, a: float, rho: float = RHO_W,
                          nterm: int = 20000) -> float:
    """Moment of the impulsive wall pressure about the base, one wall, per unit width."""
    s = 0.0
    for n in range(1, nterm + 1):
        k = k_n(n, L)
        sech = 1.0 / math.cosh(k * h) if k * h < 300 else 0.0
        s += 2.0 / (L * k ** 2) * (h ** 2 / 2.0 - h * math.tanh(k * h) / k + (1.0 - sech) / k ** 2)
    return rho * a * s


def convective_height_wall(n: int, h: float, L: float) -> float:
    """Height above the base of the resultant of the mode-n wall pressure: h - tanh(kh/2)/k."""
    k = k_n(n, L)
    return h - math.tanh(k * h / 2.0) / k


def housner_quoted(L: float, h: float):
    """Housner's membrane approximation, read in Housner (1957), eqs. 18, 21 and 26:
    M0/M = tanh(sqrt3 L/h)/(sqrt3 L/h), M1/M = (1/3) sqrt(5/2) (L/h) tanh(sqrt(5/2) h/L),
    w1^2 = (g/L) sqrt(5/2) tanh(sqrt(5/2) h/L).  L is the HALF length; h <= 1.5 L."""
    x = math.sqrt(3.0) * L / h
    m0 = math.tanh(x) / x
    q = math.sqrt(2.5)
    m1 = q / 3.0 * (L / h) * math.tanh(q * h / L)
    w1 = math.sqrt(q * g_n() / L * math.tanh(q * h / L))
    return m0, m1, w1


def fd_impulsive_mass_ratio(L: float, h: float, nx: int, nz: int) -> float:
    """Independent route: finite-difference solution of  laplace q = 0  on the
    half tank 0<=x<=L, 0<=z'<=h with  q(0)=0 (antisymmetry), q(top)=0,
    dq/dz'(bottom)=0 and dq/dx(L)=1.  Returns M_i/M = (int_0^h q(L,z')dz')/(L h).
    Cell-centred grid, second-order; the wall flux enters as a source term."""
    import scipy.sparse as sp
    import scipy.sparse.linalg as spl
    dx, dz = L / nx, h / nz
    idx = lambda i, j: i * nz + j          # i: x cell, j: z' cell (j=nz-1 is the top row)
    N = nx * nz
    rows, cols, vals = [], [], []
    b = np.zeros(N)
    for i in range(nx):
        for j in range(nz):
            p = idx(i, j)
            diag = 0.0
            # x neighbours
            if i > 0:
                rows.append(p); cols.append(idx(i - 1, j)); vals.append(1.0 / dx ** 2); diag -= 1.0 / dx ** 2
            else:   # antisymmetry plane x=0, q=0 at distance dx/2
                diag -= 2.0 / dx ** 2
            if i < nx - 1:
                rows.append(p); cols.append(idx(i + 1, j)); vals.append(1.0 / dx ** 2); diag -= 1.0 / dx ** 2
            else:   # wall: dq/dx = 1, ghost value q_{nx} = q_{nx-1} + dx
                b[p] -= 1.0 / dx
            # z neighbours
            if j > 0:
                rows.append(p); cols.append(idx(i, j - 1)); vals.append(1.0 / dz ** 2); diag -= 1.0 / dz ** 2
            # bottom: zero flux, no term
            if j < nz - 1:
                rows.append(p); cols.append(idx(i, j + 1)); vals.append(1.0 / dz ** 2); diag -= 1.0 / dz ** 2
            else:   # top surface q=0 at distance dz/2
                diag -= 2.0 / dz ** 2
            rows.append(p); cols.append(p); vals.append(diag)
    A = sp.csr_matrix((vals, (rows, cols)), shape=(N, N))
    q = spl.spsolve(A.tocsc(), b)
    # wall value: linear extrapolation from the last cell with the known slope
    qwall = np.array([q[idx(nx - 1, j)] + 0.5 * dx * 1.0 for j in range(nz)])
    return float(np.sum(qwall) * dz / (L * h))


# --------------------------------------------------------------- conduction
def film_time_constant(L: float, k: float, a: float, hf: float) -> float:
    """Slowest time constant of a wall of thickness L cooled by films hf on both faces:
    beta tan(beta) = hf (L/2)/k,  tau = (L/2)^2/(a beta^2).  Unit of time as in a."""
    bi = hf * L / 2.0 / k
    lo, hi = 0.0, math.pi / 2.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mid * math.tan(mid) < bi:
            lo = mid
        else:
            hi = mid
    return (L / 2.0) ** 2 / (a * lo ** 2)


def T_profile(x, t, T_w, T_a, q0=0.0, k=1.7, mu=1.0):
    """T(x) across a wall 0<=x<=t, faces fixed at T_w (x=0) and T_a (x=t), with
    heating q0 exp(-mu x) (W/m3, mu in 1/m)."""
    x = np.asarray(x, dtype=float)
    c = q0 / (k * mu ** 2)
    return T_w + (T_a - T_w) * x / t + c * (1.0 - np.exp(-mu * x) - (1.0 - math.exp(-mu * t)) * x / t)


def thermal_stress_free(x, T, E, nu, alpha):
    """Self-equilibrated stress in a plate whose plane sections stay plane but
    which is free to stretch and bend: sigma = E'alpha[Tbar + 12 M (x-t/2)/t^3 - T]."""
    x = np.asarray(x, dtype=float)
    T = np.asarray(T, dtype=float)
    t = x[-1] - x[0]
    Tbar = np.trapezoid(T, x) / t
    M = np.trapezoid(T * (x - t / 2.0), x)
    Ep = E / (1.0 - nu)
    return Ep * alpha * (Tbar + 12.0 * M * (x - t / 2.0) / t ** 3 - T)


def thermal_stress_bending_restrained(x, T, E, nu, alpha):
    """Stress when axial expansion is free but the curvature is prevented
    (clamped edges): sigma = -E' alpha (T - Tbar)."""
    x = np.asarray(x, dtype=float)
    T = np.asarray(T, dtype=float)
    t = x[-1] - x[0]
    Tbar = np.trapezoid(T, x) / t
    return -E / (1.0 - nu) * alpha * (T - Tbar)


# --------------------------------------------------------------- gamma heating
def muen_conc_cm() -> float:
    """Linear energy-absorption coefficient of ordinary concrete at 1 MeV, 1/cm.
    NIST mu_en/rho log-log read from the Chapter 34 overlay x NIST density."""
    s = data.nuclear()["shield_attenuation"]
    e = s["energies_MeV"]["concrete"]
    y = s["mu_en_rho"]["concrete"]
    i = e.index(1.0)
    return y[i] * s["density_g_cm3"]["concrete"]


def heating_rate(psi_MeV_cm2_s: float, mu_en_cm: float) -> float:
    """Volumetric heating rate q = mu_en * (energy fluence rate), in W/m3.
    MeV/(cm2 s) * 1/cm = MeV/(cm3 s); x 1.602e-13 J/MeV x 1e6 cm3/m3."""
    return psi_MeV_cm2_s * mu_en_cm * MEV_J * 1.0e6


# ---------------------------------------------------------------- hydration
def adiabatic_rise(Q_kJ_kg: float, cement_kg_m3: float, rho: float, cp: float) -> float:
    return Q_kJ_kg * 1.0e3 * cement_kg_m3 / (rho * cp)


def diffusivity(k: float, rho: float, cp: float) -> float:
    return k / (rho * cp)


def slab_series(x_frac: float, t_days: float, H: float, a_m2_d: float, dT_inf: float,
                tau_d: float, nterm: int = 201) -> float:
    """Exact temperature excess (K) above the face temperature at relative
    position x/H and age t, in a slab of thickness H with BOTH faces held at the
    placing temperature, hydration heat dT_inf (1 - exp(-t/tau)) released
    uniformly: the closed modal series."""
    s = 0.0
    for n in range(1, nterm + 1, 2):
        lam = a_m2_d * (n * math.pi / H) ** 2
        sn = 4.0 / (n * math.pi)
        coef = sn * dT_inf / tau_d / (lam - 1.0 / tau_d)
        s += coef * (math.exp(-t_days / tau_d) - math.exp(-lam * t_days)) * math.sin(n * math.pi * x_frac)
    return s


def slab_fd(H: float, a_m2_d: float, dT_inf: float, tau_d: float, t_end_d: float, nx: int = 50,
            fo: float = 0.4):
    """Independent route: explicit finite differences, midplane excess vs time."""
    dx = H / nx
    dt = fo * dx ** 2 / a_m2_d
    nt = int(math.ceil(t_end_d / dt))
    dt = t_end_d / nt
    th = np.zeros(nx + 1)
    ts, mids = [0.0], [0.0]
    for it in range(1, nt + 1):
        t0 = (it - 1) * dt
        src = dT_inf / tau_d * math.exp(-t0 / tau_d)
        lap = np.zeros_like(th)
        lap[1:-1] = (th[2:] - 2 * th[1:-1] + th[:-2]) / dx ** 2
        th = th + dt * (a_m2_d * lap + src)
        th[0] = th[-1] = 0.0
        ts.append(it * dt)
        mids.append(th[nx // 2])
    return np.array(ts), np.array(mids)


def slab_fd_robin(H: float, a_m2_d: float, dT_inf: float, tau_d: float, t_end_d: float,
                  hf: float, rho_cp: float, nx: int = 50):
    """As slab_fd, but both faces lose heat to the surroundings through a film
    coefficient hf (W/m2K): the face node obeys
    (rho cp dx/2) d(theta0)/dt = k (theta1-theta0)/dx - hf theta0 + q dx/2.
    Returns time, midplane excess, face excess (K)."""
    dx = H / nx
    k = a_m2_d / 86400.0 * rho_cp
    dt = 0.3 * dx ** 2 / a_m2_d
    nt = int(math.ceil(t_end_d / dt))
    dt = t_end_d / nt
    th = np.zeros(nx + 1)
    ts, mids, faces = [0.0], [0.0], [0.0]
    hfd = hf * 86400.0                      # W/m2K -> J/(day m2 K)
    for it in range(1, nt + 1):
        t0 = (it - 1) * dt
        src = dT_inf / tau_d * math.exp(-t0 / tau_d)
        new = th.copy()
        new[1:-1] = th[1:-1] + dt * (a_m2_d * (th[2:] - 2 * th[1:-1] + th[:-2]) / dx ** 2 + src)
        for i, j in ((0, 1), (nx, nx - 1)):
            new[i] = th[i] + dt * (2.0 * a_m2_d * (th[j] - th[i]) / dx ** 2
                                   - 2.0 * hfd * th[i] / (rho_cp * dx) + src)
        th = new
        ts.append(it * dt)
        mids.append(th[nx // 2])
        faces.append(th[0])
    return np.array(ts), np.array(mids), np.array(faces)


def peak_midplane(H: float, a_m2_d: float, dT_inf: float, tau_d: float):
    """Peak midplane excess and its time from the series (vectorised scan of
    0.01 ... 80 d in 0.01 d steps; the peak of every case in the chapter is
    inside that window)."""
    t = np.arange(0.01, 80.0, 0.01)[:, None]
    n = np.arange(1, 202, 2)[None, :]
    lam = a_m2_d * (n * math.pi / H) ** 2
    sn = 4.0 / (n * math.pi)
    coef = sn * dT_inf / tau_d / (lam - 1.0 / tau_d)
    v = (coef * (np.exp(-t / tau_d) - np.exp(-lam * t)) * np.sin(n * math.pi * 0.5)).sum(axis=1)
    i = int(np.argmax(v))
    return float(v[i]), float(t[i, 0])


# ----------------------------------------------------------------- cracking
def transfer_length(phi_m: float, f_ct: float, rho_s: float, tau: float) -> float:
    """l_t = phi f_ct / (4 rho_s tau)."""
    return phi_m * f_ct / (4.0 * rho_s * tau)


def first_crack_steel_stress(f_ct: float, rho_s: float, n: float) -> float:
    return f_ct * (1.0 + n * rho_s) / rho_s


def crack_width_max(sigma_s, phi_m, f_ct, rho_s, tau, E_s, E_c) -> float:
    n = E_s / E_c
    lt = transfer_length(phi_m, f_ct, rho_s, tau)
    return 2.0 * lt * (sigma_s - 0.5 * f_ct * (1.0 / rho_s + n)) / E_s


# --------------------------------------------------------------------- leak
def crack_flow_per_length(w: float, dp: float, mu: float, L: float, zeta: float = 1.0) -> float:
    """Parallel-plate (cubic-law) flow per unit crack length, m2/s."""
    return zeta * w ** 3 * dp / (12.0 * mu * L)


# ------------------------------------------------------- high-density concrete
def hdc_medium(f_iron: float):
    """Ordinary concrete plus an iron aggregate (mass fraction f_iron of the
    mixture) built with Chapter 33's Medium class and the book's NIST element
    tables; density by volume additivity with the iron density of Ch 29."""
    from homayoun.chapters import load
    m33 = load(33, "model")
    nc = m33.nist_compound("concrete")
    frac = {m33.Z_SYMBOL[z]: w * (1.0 - f_iron) for z, w in nc["mass_fraction_by_Z"].items()}
    frac["Fe"] = frac.get("Fe", 0.0) + f_iron
    rho_c = nc["density_g_cm3"]
    rho_fe = _rho_iron()
    rho = 1.0 / ((1.0 - f_iron) / rho_c + f_iron / rho_fe)
    return m33.Medium(f"concrete+Fe{f_iron:.2f}", frac, rho), rho


def _rho_iron() -> float:
    """Iron density (g/cm3), NIST STAR composition page, read by Chapter 29."""
    return float(data.nuclear()["stopping_power29"]["elements"]["Fe"]["density"])
