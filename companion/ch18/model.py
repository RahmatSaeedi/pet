"""Chapter 18 model: neutron detection and flux measurement (pure functions).

Every function is a formula derived in the chapter (equation label in the
docstring). Inputs come from data/*.yml through common.py; nothing here
reads files, so the tests can call every function directly.
"""
from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np

LN2 = math.log(2.0)
E_CHARGE = 1.602176634e-19          # C (CODATA 2018 exact; also in data)


# ---------------------------------------------------------------- reactions
def q_value(reactants: list[float], products: list[float]) -> float:
    """Q = sum of mass excesses before minus after (eq-ch18-q); same unit."""
    return float(sum(reactants) - sum(products))


def two_body_share(q: float, m1: float, m2: float) -> tuple[float, float]:
    """Kinetic energies of two products from a reaction at rest
    (eq-ch18-share): E1 = Q m2/(m1+m2), E2 = Q m1/(m1+m2)."""
    return q * m2 / (m1 + m2), q * m1 / (m1 + m2)


# ---------------------------------------------------------------- gas
def ion_pairs(e_ev: float, w_ev: float) -> float:
    """Mean number of ion pairs n0 = E/W (eq-ch18-pairs)."""
    return e_ev / w_ev


def coax_field(v: float, a: float, b: float, r: float) -> float:
    """Field in a coaxial tube E(r) = V/(r ln(b/a)) (eq-ch18-field)."""
    return v / (r * math.log(b / a))


def induced_fraction_coax(r_from: float, r_to: float, a: float, b: float) -> float:
    """Fraction of a unit charge induced on the anode when a charge moves
    from r_from to r_to in a coaxial tube (Shockley-Ramo, weighting
    potential ln(b/r)/ln(b/a)) (eq-ch18-induced)."""
    w = lambda r: math.log(b / r) / math.log(b / a)   # noqa: E731
    return w(r_to) - w(r_from)


def gas_density(p_pa: float, t_k: float, k_b: float = 1.380649e-23) -> float:
    """Number density of an ideal gas, per cm^3."""
    return p_pa / (k_b * t_k) * 1e-6


def tube_efficiency(n_cm3: float, sigma0_b: float, chord_cm: float,
                    e_ev: float = 0.0253, e0_ev: float = 0.0253) -> float:
    """Intrinsic efficiency for a 1/v converter along one chord
    (eq-ch18-eff): 1 - exp(-N sigma0 sqrt(E0/E) l)."""
    sig = sigma0_b * 1e-24 * math.sqrt(e0_ev / e_ev)
    return 1.0 - math.exp(-n_cm3 * sig * chord_cm)


def tube_efficiency_beam(n_cm3: float, sigma0_b: float, d_cm: float,
                         e_ev: float = 0.0253, e0_ev: float = 0.0253,
                         m: int = 2000) -> float:
    """Efficiency for a parallel beam perpendicular to the tube axis,
    averaged over the chords 2 sqrt(R^2 - y^2) (midpoint rule)."""
    r = d_cm / 2.0
    ys = (np.arange(m) + 0.5) / m * 2 * r - r
    ch = 2.0 * np.sqrt(r * r - ys * ys)
    sig = sigma0_b * 1e-24 * math.sqrt(e0_ev / e_ev)
    return float(np.mean(1.0 - np.exp(-n_cm3 * sig * ch)))


def wall_effect_mc(r_tube: float, e1: float, e2: float, range1: float,
                   range2: float, n: int = 200000, seed: int = 18) -> np.ndarray:
    """Deposited energy of two back-to-back products born uniformly in the
    cross-section of a long tube (2-D straight tracks, energy deposited in
    proportion to the path inside the gas; a teaching model of the wall
    effect). Returns n deposited energies."""
    rng = np.random.default_rng(seed)
    rad = r_tube * np.sqrt(rng.random(n))
    ang = 2 * math.pi * rng.random(n)
    x0, y0 = rad * np.cos(ang), rad * np.sin(ang)
    # isotropic direction in 3-D, projected on the cross-section
    mu = 2 * rng.random(n) - 1.0
    phi = 2 * math.pi * rng.random(n)
    sxy = np.sqrt(1 - mu * mu)
    ux, uy = sxy * np.cos(phi), sxy * np.sin(phi)

    def dist(sign):
        # distance to the wall along +-(ux,uy) in the plane, per unit 3-D path
        dx, dy = sign * ux, sign * uy
        a = dx * dx + dy * dy
        bq = 2 * (x0 * dx + y0 * dy)
        c = x0 * x0 + y0 * y0 - r_tube * r_tube
        with np.errstate(divide="ignore", invalid="ignore"):
            t = (-bq + np.sqrt(bq * bq - 4 * a * c)) / (2 * a)
        t = np.where(a < 1e-12, np.inf, t)
        return t

    d1, d2 = dist(1.0), dist(-1.0)
    f1 = np.minimum(1.0, d1 / range1)
    f2 = np.minimum(1.0, d2 / range2)
    return e1 * f1 + e2 * f2


# ---------------------------------------------------------------- power-range
def fc_sensitivity(m235_g: float, molar_g: float, sigma_f_b: float,
                   eps_c: float, n_a: float = 6.02214076e23) -> float:
    """Fission-chamber pulse sensitivity in counts/s per (n cm^-2 s^-1)
    (eq-ch18-fc-sens): N235 sigma_f eps_c."""
    return m235_g / molar_g * n_a * sigma_f_b * 1e-24 * eps_c


def coating_remaining(sigma_a_b: float, phi: float, t_s: float) -> float:
    """Fraction of coating nuclei left after fluence phi t (eq-ch18-fc-burn)."""
    return math.exp(-sigma_a_b * 1e-24 * phi * t_s)


def mean_current(rate: float, q_c: float) -> float:
    """Mean current of a random pulse train <I> = n q (eq-ch18-current)."""
    return rate * q_c


def cic_net(i_n: float, i_g1: float, i_g2: float, kappa: float) -> float:
    """Compensated chamber: I_net = I_n + I_g1 - kappa I_g2 (eq-ch18-cic)."""
    return i_n + i_g1 - kappa * i_g2


def campbell_moments(rate: float, q_c: float, t_p: float) -> tuple[float, float]:
    """Mean and variance of the current of rectangular pulses of charge q
    and width t_p (eq-ch18-campbell-mean, eq-ch18-campbell-var)."""
    mean = rate * q_c
    var = rate * q_c * q_c / t_p
    return mean, var


def campbell_mc(rate: float, q_c: float, t_p: float, t_total: float,
                dt: float, seed: int = 1818) -> tuple[float, float]:
    """Monte Carlo check of Campbell's theorem: Poisson arrivals, rectangular
    pulses, sampled current on a grid of step dt."""
    rng = np.random.default_rng(seed)
    nsteps = int(round(t_total / dt))
    w = max(1, int(round(t_p / dt)))
    arrivals = rng.poisson(rate * dt, nsteps + w)
    cs = np.cumsum(np.concatenate([[0], arrivals]))
    count_in_window = cs[w:w + nsteps] - cs[0:nsteps]
    current = count_in_window * q_c / t_p
    return float(current.mean()), float(current.var())


# ---------------------------------------------------------------- SPND
@dataclass
class Rhodium:
    lam1: float          # Rh-104 ground state decay constant, 1/s
    lam2: float          # Rh-104m decay constant, 1/s
    b_m: float           # fraction of captures that feed Rh-104m
    b_it: float          # IT fraction of Rh-104m (to the ground state)
    p_prompt: float      # prompt share of the equilibrium current


def spnd_step(t: np.ndarray | float, rh: Rhodium) -> np.ndarray:
    """Current after a flux step from 0 to 1 at t = 0, as a fraction of its
    final value (eq-ch18-spnd-step). Delayed current is proportional to the
    Rh-104 ground-state decay rate (betas of Rh-104m neglected); prompt part
    jumps at once. Closed form of the two-member chain with a source."""
    t = np.asarray(t, dtype=float)
    l1, l2, bm, bi = rh.lam1, rh.lam2, rh.b_m, rh.b_it
    # equilibrium decay rate of the ground state per unit capture rate
    a_inf = (1 - bm) + bm * bi
    # isomer: N2 = (bm/l2)(1 - e^{-l2 t}); feed to ground state bi*l2*N2
    direct = (1 - bm) * (1 - np.exp(-l1 * t))
    via = bm * bi * (1 - (l2 * np.exp(-l1 * t) - l1 * np.exp(-l2 * t)) / (l2 - l1))
    delayed = (direct + via) / a_inf
    return rh.p_prompt + (1 - rh.p_prompt) * delayed


def spnd_drop(t: np.ndarray | float, rh: Rhodium) -> np.ndarray:
    """Current after a flux step from 1 to 0 (complement of the rise for a
    linear system that started at equilibrium)."""
    return 1.0 - spnd_step(t, rh)


def spnd_sensitivity(n_rh_cm3: float, vol_cm3: float, sigma_b: float,
                     eta_beta: float) -> float:
    """Equilibrium delayed current per unit flux, A per (n cm^-2 s^-1)
    (eq-ch18-spnd-sens): N sigma V e eta."""
    return n_rh_cm3 * vol_cm3 * sigma_b * 1e-24 * E_CHARGE * eta_beta


def time_to_fraction(func, frac: float, rh: Rhodium, t_max: float = 5000.0) -> float:
    """Time at which func(t, rh) first reaches frac (bisection)."""
    lo, hi = 0.0, t_max
    if func(np.array([hi]), rh)[0] < frac:
        return float("inf")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if func(np.array([mid]), rh)[0] < frac:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------- statistics
def net_rate(n_g: float, t_g: float, n_b: float, t_b: float) -> tuple[float, float]:
    """Net rate and its standard uncertainty (eq-ch18-net, eq-ch18-net-var)."""
    r = n_g / t_g - n_b / t_b
    u = math.sqrt(n_g / t_g ** 2 + n_b / t_b ** 2)
    return r, u


def optimal_split(r_g: float, r_b: float) -> float:
    """t_g / t_b that minimises the net-rate variance (eq-ch18-split)."""
    return math.sqrt(r_g / r_b)


def time_for_precision(r_g: float, r_b: float, u_target: float) -> tuple[float, float, float]:
    """Total time T, t_g and t_b for a relative net-rate uncertainty u_target
    with the optimal split (eq-ch18-time)."""
    rn = r_g - r_b
    total = (math.sqrt(r_g) + math.sqrt(r_b)) ** 2 / (u_target * rn) ** 2
    tg = total * math.sqrt(r_g) / (math.sqrt(r_g) + math.sqrt(r_b))
    return total, tg, total - tg


def currie_limits(b_counts: float, t_ratio: float = 1.0, k_a: float = 1.645,
                  k_b: float = 1.645) -> tuple[float, float]:
    """Decision threshold L_C and detection limit L_D in net counts for a
    background of b_counts measured over t_b = t_g / t_ratio... here the
    paired case t_b = t_g (t_ratio = 1): sigma0 = sqrt(2B) (eq-ch18-lc,
    eq-ch18-ld). General t_ratio = t_g/t_b: sigma0^2 = B(1 + t_ratio)."""
    s0 = math.sqrt(b_counts * (1.0 + t_ratio))
    lc = k_a * s0
    # L_D = L_C + k_b sigma_D with sigma_D^2 = L_D + sigma0^2 (k_a = k_b form)
    if abs(k_a - k_b) < 1e-12:
        ld = k_b * k_b + 2 * lc
    else:
        ld = lc
        for _ in range(200):
            ld = lc + k_b * math.sqrt(ld + s0 * s0)
    return lc, ld


# ---------------------------------------------------------------- dead time
def nonpar_obs(n: float, tau: float) -> float:
    return n / (1.0 + n * tau)


def par_obs(n: float, tau: float) -> float:
    return n * math.exp(-n * tau)


def nonpar_true(m: float, tau: float) -> float:
    """Invert eq-ch02-nonpar: n = m/(1 - m tau)."""
    return m / (1.0 - m * tau)


def par_true_low(m: float, tau: float, iters: int = 200) -> float:
    """Low-branch inverse of eq-ch02-par by fixed-point iteration."""
    n = m
    for _ in range(iters):
        n = m * math.exp(n * tau)
    return n


def two_source_tau(m1: float, m2: float, m12: float, mb: float = 0.0) -> float:
    """Non-paralyzable dead time from the two-source method, exact solution
    (eq-ch18-twosrc) of n1 + n2 = n12 + nb."""
    x = m1 * m2 - mb * m12
    y = m1 * m2 * (m12 + mb) - mb * m12 * (m1 + m2)
    z = y * (m1 + m2 - m12 - mb) / x ** 2
    return x * (1.0 - math.sqrt(1.0 - z)) / y


def two_source_tau_first(m1: float, m2: float, m12: float) -> float:
    """First-order two-source estimate (no background):
    tau ~ (m1 + m2 - m12)/(2 m1 m2)."""
    return (m1 + m2 - m12) / (2.0 * m1 * m2)


def two_source_tau_par(m1: float, m2: float, m12: float) -> float:
    """Paralyzable dead time from the two-source data by bisection: find
    tau with n1(tau) + n2(tau) = n12(tau) on the low branch."""
    def g(tau):
        return (par_true_low(m1, tau) + par_true_low(m2, tau)
                - par_true_low(m12, tau))
    lo, hi = 0.0, 0.9 / (math.e * m12)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if g(mid) > 0:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def decaying_source_line(t: np.ndarray, m: np.ndarray, lam: float) -> tuple[float, float]:
    """Non-paralyzable: m e^{lam t} = n0 - n0 tau m. Straight line in m;
    returns (n0, tau) from a least-squares fit (eq-ch18-decay-line)."""
    y = m * np.exp(lam * t)
    a = np.vstack([np.ones_like(m), m]).T
    c, *_ = np.linalg.lstsq(a, y, rcond=None)
    n0 = float(c[0])
    tau = float(-c[1] / n0)
    return n0, tau


# ---------------------------------------------------------------- foils
def target_nuclei(mass_g: float, theta: float, molar_g: float,
                  n_a: float = 6.02214076e23) -> float:
    """N_t = m theta N_A / M (eq-ch18-nt)."""
    return mass_g * theta * n_a / molar_g


def factors(lam: float, t_irr: float, t_d: float, t_c: float) -> tuple[float, float, float]:
    """Saturation, decay and counting factors F_s, F_d, F_c (eq-ch18-rate)."""
    fs = 1.0 - math.exp(-lam * t_irr)
    fd = math.exp(-lam * t_d)
    fc = (1.0 - math.exp(-lam * t_c)) / (lam * t_c)
    return fs, fd, fc


def counts_from_rate(r: float, n_t: float, lam: float, t_irr: float, t_d: float,
                     t_c: float, eps: float, i_g: float) -> float:
    """Expected net peak counts C (eq-ch18-counts)."""
    fs, fd, fc = factors(lam, t_irr, t_d, t_c)
    return eps * i_g * n_t * r * fs * fd * fc * t_c


def rate_from_counts(c: float, n_t: float, lam: float, t_irr: float, t_d: float,
                     t_c: float, eps: float, i_g: float, t_live: float | None = None,
                     ) -> float:
    """Reaction rate per target nucleus from net peak counts (eq-ch18-rate).
    With a live time t_live the counts are scaled by t_c/t_live."""
    fs, fd, fc = factors(lam, t_irr, t_d, t_c)
    corr = t_c / t_live if t_live else 1.0
    return c * corr / (eps * i_g * n_t * fs * fd * fc * t_c)


def burnup_factor(sigma_t_b: float, phi: float, t_irr: float, lam: float,
                  sigma_p_b: float = 0.0) -> float:
    """Ratio of the true EOB activity to the thin-target formula when the
    target burns (sigma_t) and the product burns (sigma_p) (eq-ch18-burn)."""
    a = sigma_t_b * 1e-24 * phi
    lp = lam + sigma_p_b * 1e-24 * phi
    exact = lam * (math.exp(-a * t_irr) - math.exp(-lp * t_irr)) / (lp - a)
    thin = 1.0 - math.exp(-lam * t_irr)
    return exact / thin


def g_thermal_slab(tau: float) -> float:
    """Thin-foil thermal self-shielding in an isotropic field, no flux
    depression (eq-ch18-gth): G = (1 - 2 E3(tau)) / (2 tau)."""
    from scipy.special import expn
    if tau < 1e-12:
        return 1.0
    return (1.0 - 2.0 * expn(3, tau)) / (2.0 * tau)


def gamma_self_absorption(mu_t: float) -> float:
    """Slab average escape for photons leaving one face normally
    (eq-ch18-selfabs): (1 - e^{-mu t}) / (mu t)."""
    if mu_t < 1e-12:
        return 1.0
    return (1.0 - math.exp(-mu_t)) / mu_t


def history_factor(powers: list[float], durations: list[float], lam: float) -> float:
    """Saturation factor for a piecewise-constant power history, relative to
    the last-interval power... returns sum_j (P_j/P_ref)(1 - e^{-lam dt_j})
    e^{-lam (time after interval j to EOB)} with P_ref = powers[-1]
    (eq-ch18-history)."""
    pref = powers[-1]
    total = 0.0
    after = 0.0
    for p, d in zip(reversed(powers), reversed(durations)):
        total += (p / pref) * (1 - math.exp(-lam * d)) * math.exp(-lam * after)
        after += d
    return total


# ---------------------------------------------------------------- Cd / Westcott
def westcott_w(e0: float, ecd: float) -> float:
    """W' = (4/sqrt(pi)) sqrt(E0/E_Cd): the 1/v part above E_Cd in Westcott
    units (eq-ch18-cd-westcott)."""
    return 4.0 / math.sqrt(math.pi) * math.sqrt(e0 / ecd)


def rcd_westcott(g: float, s0: float, idx: float, w: float, f_cd: float = 1.0) -> float:
    """Cd ratio in Westcott form: (g + r s0) / (F_Cd r (s0 + W'))."""
    return (g + idx * s0) / (f_cd * idx * (s0 + w))


def index_from_rcd(rcd: float, g: float, s0: float, w: float, f_cd: float = 1.0) -> float:
    """Invert rcd_westcott for the epithermal index r_e sqrt(T/T0)
    (eq-ch18-index)."""
    return g / (f_cd * rcd * (s0 + w) - s0)


def s0_value(i0: float, sigma0: float, e0: float, ecd: float) -> float:
    """eq-ch06-s0."""
    return 2.0 / math.sqrt(math.pi) * (i0 - 2.0 * math.sqrt(e0 / ecd) * sigma0) / sigma0


# ---------------------------------------------------------------- unfolding
def unfold_wls(a: np.ndarray, r: np.ndarray, v_r: np.ndarray, phi0: np.ndarray,
               v0: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Generalised least squares with a prior (eq-ch18-prior):
    phi = phi0 + K (r - A phi0), K = V0 A^T (A V0 A^T + Vr)^-1;
    returns (phi, posterior covariance)."""
    s = a @ v0 @ a.T + v_r
    k = v0 @ a.T @ np.linalg.inv(s)
    phi = phi0 + k @ (r - a @ phi0)
    v = v0 - k @ a @ v0
    return phi, v


def condition_number(a: np.ndarray) -> float:
    sv = np.linalg.svd(a, compute_uv=False)
    return float(sv[0] / sv[-1])


# ---------------------------------------------------------------- mapping
def cosine_fit(z: np.ndarray, y: np.ndarray, h_grid: np.ndarray,
               w: np.ndarray | None = None) -> tuple[float, float, float, float]:
    """Fit y = phi0 cos(pi (z - z0)/H) by scanning H and solving the linear
    problem y = c1 cos(Bz) + c2 sin(Bz) for each B = pi/H (eq-ch18-cosine).
    Returns (phi0, z0, H, rms residual)."""
    if w is None:
        w = np.ones_like(y)
    best = None
    for h in h_grid:
        b = math.pi / h
        a = np.vstack([np.cos(b * z), np.sin(b * z)]).T * w[:, None]
        c, *_ = np.linalg.lstsq(a, y * w, rcond=None)
        res = y - (c[0] * np.cos(b * z) + c[1] * np.sin(b * z))
        rms = float(np.sqrt(np.mean((res * w) ** 2)))
        if best is None or rms < best[3]:
            phi0 = math.hypot(c[0], c[1])
            z0 = math.atan2(c[1], c[0]) / b
            best = (phi0, z0, float(h), rms)
    return best


def chopped_cosine_ratio(h_active: float, h_ext: float) -> float:
    """Axial average over the active height / midplane value of a chopped
    cosine (eq-ch10 recap): (2 H/(pi h)) sin(pi h/(2H))."""
    return 2 * h_ext / (math.pi * h_active) * math.sin(math.pi * h_active / (2 * h_ext))


# ---------------------------------------------------------------- gamma heating
def adiabatic_rate(q_w_per_g: float, cp_j_per_gk: float) -> float:
    """dT/dt = q/c_p (eq-ch18-adiabatic), K/s."""
    return q_w_per_g / cp_j_per_gk


def calorimeter_temperature(t: np.ndarray, q: float, cp: float, h_l: float,
                            t0: float = 0.0) -> np.ndarray:
    """Temperature rise of a lumped calorimeter with heat loss h_l (W/(g K))
    (eq-ch18-cooling): dT/dt = q/cp - (h_l/cp) T."""
    tau = cp / h_l
    t_inf = q / h_l
    return t_inf + (t0 - t_inf) * np.exp(-np.asarray(t) / tau)


def gamma_thermometer_dt(q_w_per_g: float, rho_g_cm3: float, r_cm: float,
                         k_w_per_cmk: float) -> float:
    """Centre-to-surface temperature difference of a long solid cylinder
    with uniform heating (eq-ch18-gt): q rho r^2 / (4 k)."""
    return q_w_per_g * rho_g_cm3 * r_cm ** 2 / (4.0 * k_w_per_cmk)


# ---------------------------------------------------------------- uncertainty
def product_rel_unc(rel: list[float]) -> float:
    """Relative standard uncertainty of a product/quotient of independent
    factors (eq-ch18-product)."""
    return math.sqrt(sum(x * x for x in rel))


def ratio_rel_unc(u1: float, u2: float, rho: float) -> float:
    """Relative uncertainty of x1/x2 with correlation rho (eq-ch18-ratio)."""
    return math.sqrt(u1 * u1 + u2 * u2 - 2 * rho * u1 * u2)


def diff_unc(x1: float, x2: float, u1: float, u2: float, rho: float) -> float:
    """Absolute uncertainty of x1 - x2 with correlation rho (eq-ch18-cov)."""
    return math.sqrt(u1 * u1 + u2 * u2 - 2 * rho * u1 * u2)


def rect_std(half_width: float) -> float:
    """Standard uncertainty of a rectangular distribution (eq-ch18-rect)."""
    return half_width / math.sqrt(3.0)


def gamma_thermometer_axial_dt(q_w_per_g: float, rho_g_cm3: float, l_cm: float,
                               k_w_per_cmk: float) -> float:
    """Temperature difference between the middle of an insulated section of
    length l (heated uniformly, cooled only at both ends) and its ends
    (eq-ch18-gt): q rho (l/2)^2 / (2 k) = q rho l^2 / (8 k)."""
    return q_w_per_g * rho_g_cm3 * l_cm ** 2 / (8.0 * k_w_per_cmk)


def fit_exponential_rise(t: np.ndarray, y: np.ndarray, tau_grid: np.ndarray
                         ) -> tuple[float, float, float]:
    """Fit y = T_inf (1 - exp(-t/tau)) by scanning tau and solving the linear
    least-squares problem for T_inf at each tau. Returns (T_inf, tau, rms)."""
    best = None
    for tau in tau_grid:
        x = 1.0 - np.exp(-t / tau)
        t_inf = float(x @ y / (x @ x))
        rms = float(np.sqrt(np.mean((y - t_inf * x) ** 2)))
        if best is None or rms < best[2]:
            best = (t_inf, float(tau), rms)
    return best
