r"""Chapter 59 model: pure functions of the cyclotron-facility lessons.  No data are read here; every
physical input arrives as an argument (common.py reads them by name).  Raw strings only."""
from __future__ import annotations

import math

import numpy as np

_trapz = getattr(np, 'trapezoid', None) or np.trapz
N_A = 6.02214076e23
G_N = 9.80665


# ------------------------------------------------------------------ decay helpers
def decay_const(half_life_s: float) -> float:
    return math.log(2.0) / half_life_s


def build(R: float, lam: float, t: float) -> float:
    """Activity (Bq) at time t of a nuclide made at constant rate R (atoms/s): R (1 - exp(-lam t))."""
    return R * (-math.expm1(-lam * t))


def doubling(x: float) -> float:
    """What a store holds at the end of a run of 2T over what it holds after T, x = kT: (1-e^-2x)/(1-e^-x) = 1 + e^-x."""
    return 1.0 + math.exp(-x)


# ------------------------------------------------------------------ vault geometry and mass
def outer_dims(interior, t_wall_m, t_roof_m, t_floor_m):
    a, b, h = interior
    return a + 2.0 * t_wall_m, b + 2.0 * t_wall_m, h + t_roof_m + t_floor_m


def concrete_volume(interior, t_wall_m, t_roof_m, t_floor_m):
    """Volume of a closed box shell minus the interior (m3); maze, door and penetrations ignored."""
    A, B, H = outer_dims(interior, t_wall_m, t_roof_m, t_floor_m)
    a, b, h = interior
    return A * B * H - a * b * h


def floor_pressure_kPa(mass_t: float, plan_area_m2: float) -> float:
    return mass_t * 1000.0 * G_N / plan_area_m2 / 1000.0


# ------------------------------------------------------------------ air activation (Chapter 32 supplies P)
def air_steady_activity(P: float, lam: float, lam_v: float) -> float:
    """Steady activity (Bq) of a species made at P atoms/s, decaying at lam and flushed at lam_v."""
    return lam * P / (lam + lam_v)


def air_build_atoms(P: float, lam: float, lam_v: float, t: float) -> float:
    k = lam + lam_v
    return P * (-math.expm1(-k * t)) / k


def survive_plug(lam: float, t_d: float) -> float:
    """Fraction surviving a plug-flow delay of duration t_d."""
    return math.exp(-lam * t_d)


def survive_mixed(lam: float, tau: float) -> float:
    """Fraction surviving a perfectly mixed tank of mean residence tau (steady flow)."""
    return 1.0 / (1.0 + lam * tau)


def survive_tanks(lam: float, tau: float, n: int) -> float:
    """n equal mixed tanks in series with total residence tau; n -> infinity gives the plug limit."""
    return (1.0 + lam * tau / n) ** (-n)


def threshold_nxn(q_mev: float, a_target: float) -> float:
    """Threshold (MeV) of an endothermic (n,2n)-type reaction, q_mev < 0, target mass number a."""
    return -q_mev * (a_target + 1.0) / a_target


# ------------------------------------------------------------------ neutron spectrum of the water target
def lab_interval(ep: float, q: float, a_t: float = 18.0):
    """Lab energy interval (emin, emax) of the neutron of A(p,n)B for isotropic emission in the CM,
    target mass number a_t, proton energy ep (MeV), Q-value q (MeV).  Uniform in between."""
    tcm = ep * a_t / (a_t + 1.0)
    tn = (tcm + q) * a_t / (a_t + 1.0)
    ev = ep / (a_t + 1.0) ** 2
    if tn <= 0.0:
        return 0.0, 0.0
    lo = (math.sqrt(tn) - math.sqrt(ev)) ** 2
    hi = (math.sqrt(tn) + math.sqrt(ev)) ** 2
    return lo, hi


def frac_above(lo: float, hi: float, e_thr: float) -> float:
    if hi <= lo:
        return 1.0 if lo > e_thr else 0.0
    return min(1.0, max(0.0, (hi - e_thr) / (hi - lo)))


def mean_xs_uniform(lo: float, hi: float, e_tab, s_tab) -> float:
    """Mean of a tabulated cross section over a uniform energy interval (trapezoid on a fine grid)."""
    if hi <= lo:
        return float(np.interp(lo, e_tab, s_tab, left=0.0, right=0.0))
    e = np.linspace(lo, hi, 201)
    s = np.interp(e, e_tab, s_tab, left=0.0, right=0.0)
    return float(_trapz(s, e) / (hi - lo))


def spectrum_average(eps, weights, q, a_t, e_thr, e_tab=None, s_tab=None):
    """Weighted over proton energies: (fraction of neutrons above e_thr, mean sigma in barn or None)."""
    wsum = sum(weights)
    fa = sum(w * frac_above(*lab_interval(ep, q, a_t), e_thr) for ep, w in zip(eps, weights)) / wsum
    sg = None
    if e_tab is not None:
        sg = sum(w * mean_xs_uniform(*lab_interval(ep, q, a_t), e_tab, s_tab) for ep, w in zip(eps, weights)) / wsum
    return fa, sg


def flux_point(S: float, d_m: float) -> float:
    """Uncollided fluence rate (n/(cm2 s)) at distance d from an isotropic point source of S n/s."""
    return S / (4.0 * math.pi * (d_m * 100.0) ** 2)


def water_n_density(rho_g_cm3: float, m_h2o: float, abund_o16: float) -> float:
    """O-16 atoms per cm3 of water."""
    return rho_g_cm3 * N_A / m_h2o * abund_o16


def plug_flow_activity_flow(rv: float, lam: float, tau: float, Q_cm3_s: float) -> float:
    """Activity flow (Bq) leaving an irradiated plug-flow region: rv atoms/(cm3 s) made inside,
    residence tau (s), volume flow Q."""
    conc = rv * (-math.expm1(-lam * tau))      # Bq/cm3 at the exit: rv (1 - e^{-lam tau}) / lam * lam
    return conc * Q_cm3_s


# ------------------------------------------------------------------ concrete activation
def atoms_per_g(mass_fraction: float, atomic_weight: float, isotopic_fraction: float = 1.0) -> float:
    return mass_fraction * isotopic_fraction * N_A / atomic_weight


def activity_after(n_per_g: float, sigma_b: float, phi: float, lam: float, t_s: float, duty: float,
                   epi_ratio: float = 0.0) -> float:
    """Bq/g after t_s with beam duty `duty`: R = N sigma phi (1 + epi_ratio) duty, A = R (1 - e^{-lam t}).
    epi_ratio = I0 / (f sigma0) is the epithermal addition (0 for a thermal-only estimate)."""
    R = n_per_g * sigma_b * 1e-24 * phi * (1.0 + epi_ratio) * duty
    return R * (-math.expm1(-lam * t_s))


def depth_profile(a0: float, lam_act_cm: float, x_cm: float) -> float:
    return a0 * math.exp(-x_cm / lam_act_cm)


def two_group_wall(J0: float, j_in: float, sig_r: float, kappa: float, D: float):
    """Slow-neutron flux in a thick wall, one-dimensional: fast neutrons (J0 per cm2 s) slow down with density
    sig_r J0 exp(-sig_r x); slow neutrons diffuse; j_in slow neutrons per cm2 s arrive from the room.
    Returns (A1, B): phi(x) = A1 exp(-kappa x) + B exp(-sig_r x)."""
    B = sig_r * J0 / (D * (kappa ** 2 - sig_r ** 2))
    A1 = (j_in - B * (0.25 + 0.5 * D * sig_r)) / (0.25 + 0.5 * D * kappa)
    return A1, B


def removal_depth_cm(a0: float, a_ref: float, lam_act_cm: float) -> float:
    """Depth at which the profile falls to the reference concentration (0 if already below)."""
    if a0 <= a_ref:
        return 0.0
    return lam_act_cm * math.log(a0 / a_ref)


def decay_time_to_reference(a0: float, a_ref: float, lam: float) -> float:
    if a0 <= a_ref:
        return 0.0
    return math.log(a0 / a_ref) / lam


def share_fraction_in_layer(x_cm: float, lam_act_cm: float) -> float:
    """Fraction of the activation of a semi-infinite wall that lies within depth x."""
    return -math.expm1(-x_cm / lam_act_cm)


# ------------------------------------------------------------------ transfer line
def line_dose_rate(gamma: float, a_L_MBq_m: float, ell_m: float, a_m: float) -> float:
    """Air-kerma rate (uGy/h) at perpendicular distance a from the MIDPOINT of a uniform line source
    of length ell and activity per metre a_L, bare: Gamma a_L (2 arctan(ell/2a)) / a."""
    return gamma * a_L_MBq_m * 2.0 * math.atan(ell_m / (2.0 * a_m)) / a_m


def point_limit(gamma: float, a_total_MBq: float, a_m: float) -> float:
    return gamma * a_total_MBq / a_m ** 2


def infinite_line_limit(gamma: float, a_L_MBq_m: float, a_m: float) -> float:
    return gamma * a_L_MBq_m * math.pi / a_m


def line_dose_numeric(gamma: float, a_L_MBq_m: float, ell_m: float, a_m: float, n: int = 4000) -> float:
    """Midpoint-rule sum of point-source contributions along the line (same model, numerical)."""
    dz = ell_m / n
    s = 0.0
    for i in range(n):
        z = -ell_m / 2.0 + (i + 0.5) * dz
        s += a_L_MBq_m * dz / (a_m ** 2 + z * z)
    return gamma * s


def line_dose_shielded(gamma, a_L, ell, a_m, mu_cm, x_cm, bfun, n: int = 2000, slant: bool = True) -> float:
    """Line source under a flat slab of thickness x (cm) of material mu (1/cm); observer at
    perpendicular distance a (m) above the line, slab in between.  Each element is seen along a slant
    path x / cos(theta); `slant=False` uses the perpendicular path for every element."""
    dz = ell / n
    s = 0.0
    for i in range(n):
        z = -ell / 2.0 + (i + 0.5) * dz
        r2 = a_m ** 2 + z * z
        cos = a_m / math.sqrt(r2)
        path = x_cm / cos if slant else x_cm
        X = mu_cm * path
        s += a_L * dz / r2 * math.exp(-X) * float(bfun(X))
    return gamma * s


# ------------------------------------------------------------------ services (heat balance)
def water_flow_L_min(power_kW: float, dT_K: float, cp: float, rho: float) -> float:
    return power_kW * 1000.0 / (cp * dT_K) / rho * 1000.0 * 60.0


# ------------------------------------------------------------------ interlock architecture
def pfd_1oo1(p: float) -> float:
    return p


def pfd_1oo2(p: float, beta: float) -> float:
    """Probability that BOTH channels fail on a demand: beta p (common cause) + ((1-beta) p)^2."""
    return beta * p + ((1.0 - beta) * p) ** 2


def pfd_series_chain(ps) -> float:
    """A chain of interlocks in series, each able to stop the beam alone (1oo n of different devices):
    failure needs every device to fail: product (independent)."""
    out = 1.0
    for p in ps:
        out *= p
    return out


def pfd_from_rate(lam_du_per_h: float, test_h: float) -> float:
    """Average probability of failure on demand of a periodically tested channel: lam T / 2."""
    return lam_du_per_h * test_h / 2.0


def events_per_year(demands: float, pfd: float) -> float:
    return demands * pfd


# ------------------------------------------------------------------ maintenance and decay of access dose
def mix_rate(t_s: float, shares: dict, lams: dict, r0: float) -> float:
    return r0 * sum(s * math.exp(-lams[k] * t_s) for k, s in shares.items())


def time_to_rate(r_ref: float, shares: dict, lams: dict, r0: float) -> float:
    """First time (s) the decaying mixture falls to r_ref (monotone decreasing: bisection)."""
    if mix_rate(0.0, shares, lams, r0) <= r_ref:
        return 0.0
    lo, hi = 0.0, 3.0e8
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mix_rate(mid, shares, lams, r0) > r_ref:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def task_dose_uSv(t_wait_s: float, task_s: float, shares, lams, r0, crew: int, dist_factor: float, n: int = 400) -> float:
    """Collective dose of a task started t_wait after shutdown (trapezoid on the decaying rate)."""
    dt = task_s / n
    s = 0.0
    for i in range(n + 1):
        w = 0.5 if i in (0, n) else 1.0
        s += w * mix_rate(t_wait_s + i * dt, shares, lams, r0)
    avg = s * dt / task_s
    return crew * avg * dist_factor * task_s / 3600.0


# ------------------------------------------------------------------ wall as a decision
def thickness_change_cm(lam_cm: float, factor: float) -> float:
    """A change of the dose by `factor` shifts a wall by lam ln(factor)."""
    return lam_cm * math.log(factor)


# ------------------------------------------------------------------ installation geometry
def block_mass_t(dims_m, rho_g_cm3: float) -> float:
    return dims_m[0] * dims_m[1] * dims_m[2] * rho_g_cm3


def fits_through(width_m: float, height_m: float, part_dims_m) -> bool:
    """Whether a box part passes a rectangular opening in at least one orientation (axis-aligned)."""
    d = sorted(part_dims_m)
    w, h = sorted([width_m, height_m])
    return d[0] <= w and d[1] <= h


def corner_max_length(w1: float, w2: float) -> float:
    """Longest zero-width rod that can be turned round a right-angle corner between corridors of widths
    w1 and w2 (the ladder problem): (w1^(2/3) + w2^(2/3))^(3/2)."""
    return (w1 ** (2.0 / 3.0) + w2 ** (2.0 / 3.0)) ** 1.5


def corner_max_length_width(w1: float, w2: float, b: float, n: int = 20001) -> float:
    """Longest part of width b that can be turned round a right-angle corner between corridors of widths w1
    and w2: the minimum over the tilt angle theta of w2/cos + w1/sin - b/(sin cos), found on a fine grid
    (numerical minimum of the exact expression; b = 0 gives the ladder problem)."""
    best = float("inf")
    for i in range(1, n):
        th = 0.5 * math.pi * i / n
        sn, cs = math.sin(th), math.cos(th)
        best = min(best, w2 / cs + w1 / sn - b / (sn * cs))
    return best
