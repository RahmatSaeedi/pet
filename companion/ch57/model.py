r"""Chapter 57 model: pure functions for hot-cell facility arithmetic.
No data is read here; every input is an argument.  Raw strings only."""
from __future__ import annotations

import math


# ------------------------------------------------------------------ source and wall
def mu_en_air(E_MeV, Etab, mutab):
    """mu_en/rho of air by log-log interpolation (same rule as Chapter 32)."""
    import numpy as np
    return float(np.exp(np.interp(np.log(E_MeV), np.log(Etab), np.log(mutab))))


def line_weights(lines, Etab, mutab):
    """Per-line share of the unshielded air kerma: y E (mu_en/rho)_air / sum.
    lines = [[E_keV, y], ...].  Returns [(E_MeV, w), ...] (w sums to 1)."""
    raw = [(E / 1e3, y * (E / 1e3) * mu_en_air(E / 1e3, Etab, mutab)) for E, y in lines]
    s = sum(w for _, w in raw)
    return [(E, w / s) for E, w in raw]


def split_weights(weights, e_cut):
    """Lines at or above e_cut are kept, the rest are dropped (treated as absorbed).
    Returns (kept, share_dropped)."""
    kept = [(E, w) for E, w in weights if E >= e_cut]
    return kept, sum(w for E, w in weights if E < e_cut)


def transmission(kept, mu_of_E, x_cm):
    """Narrow-beam transmission of the kept lines: sum w exp(-mu x)."""
    return sum(w * math.exp(-mu_of_E(E) * x_cm) for E, w in kept)


def thickness_for(T, kept, mu_of_E, hi=60.0):
    """Thickness (cm) at which the transmission falls to T (bisection)."""
    if T >= 1.0:
        return 0.0
    lo = 0.0
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if transmission(kept, mu_of_E, mid) > T:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def kerma_rate(A_MBq, gammaK, d_m):
    """Unshielded air kerma rate uGy/h at d from A (MBq): A gammaK / d^2."""
    return A_MBq * gammaK / d_m ** 2


def required_T(P, A_MBq, gammaK, d_m):
    return P / kerma_rate(A_MBq, gammaK, d_m)


def tvl_asymptote(kept, mu_of_E):
    """Slope of the tail: the smallest mu among kept lines carries it (cm)."""
    return math.log(10.0) / min(mu_of_E(E) for E, _ in kept)


# ------------------------------------------------------------------ decay and line
def decay_fraction(t_min, half_life_s):
    return 0.5 ** (t_min * 60.0 / half_life_s)


def wait_time_h(A0, A1, half_life_s):
    """Hours to decay from A0 to A1: T log2(A0/A1)."""
    return half_life_s / 3600.0 * math.log2(A0 / A1)


# ------------------------------------------------------------------ box
def shield_mass_kg(area_m2, x_cm, rho_g_cm3):
    return area_m2 * x_cm * 1e-2 * rho_g_cm3 * 1e3


def box_surface_m2(W, D, H, with_floor=False, back=True):
    """Wall areas of a rectangular cell shell: front, back, two sides, roof (+ floor)."""
    s = 2 * H * D + W * H + (W * H if back else 0.0) + W * D
    return s + (W * D if with_floor else 0.0)


def shell_mass_kg(W, D, H, x_cm, rho_g_cm3):
    """Exact mass of a shell of thickness x around a W x D x H cavity: four walls and a roof, no floor."""
    t = x_cm / 100.0
    vol = (W + 2 * t) * (D + 2 * t) * (H + t) - W * D * H
    return vol * rho_g_cm3 * 1e3


def areal_load_kN_m2(x_cm, rho_g_cm3, g=9.80665):
    return rho_g_cm3 * 1e3 * x_cm * 1e-2 * g / 1e3


# ------------------------------------------------------------------ penetration
def theta_clear_deg(a_mm, w_mm):
    """Largest angle (deg, from the bore axis) at which a straight line still passes."""
    return math.degrees(math.atan2(2 * a_mm, w_mm))


def min_wall_path_cm(a_mm, w_mm, theta_deg):
    """Shortest wall path of a line at angle theta through a bore: w/cos - 2a/sin (cm), 0 if clear."""
    th = math.radians(theta_deg)
    if theta_deg <= 0.0:
        return 0.0
    L = w_mm / math.cos(th) - 2 * a_mm / math.sin(th)
    return max(L, 0.0) / 10.0


# ------------------------------------------------------------------ window
def window_view_half_angle_deg(W, t, e):
    """Half angle of the field seen through a plain window of width W, thickness t, eye at e."""
    return math.degrees(math.atan(W / (2 * (e + t))))


def tapered_half_angle_deg(W_out, t, e, taper_deg):
    """Same, with the opening widening toward the inside by taper_deg on each side."""
    s_edge = (W_out / 2) / e                       # the near edge, no thickness: the ceiling
    s_far = (W_out / 2 + t * math.tan(math.radians(taper_deg))) / (e + t)   # far edge, widened
    return math.degrees(math.atan(min(s_edge, s_far)))


def glass_for_equivalent(x_pb_cm, mu_pb, mu_glass):
    return x_pb_cm * mu_pb / mu_glass


def darkening_transmittance(kappa_per_Gy, dose_Gy):
    return math.exp(-kappa_per_Gy * dose_Gy)


def dose_years_to(kappa, T_target, dose_per_year_Gy):
    """Years until the optical transmittance exp(-kappa D) falls to T_target."""
    return -math.log(T_target) / (kappa * dose_per_year_Gy)


# ------------------------------------------------------------------ manipulator
def reach_fraction(W, D, wall_m, reach_m, pivots_x, n=400):
    """Fraction of the cell floor (W wide, D deep, measured from the inner face)
    within reach of at least one pivot sitting at depth -wall/2 behind the inner face."""
    hit = 0
    for i in range(n):
        x = (i + 0.5) * W / n
        for j in range(n):
            y = (j + 0.5) * D / n
            for px in pivots_x:
                if math.hypot(x - px, y + wall_m / 2) <= reach_m:
                    hit += 1
                    break
    return hit / (n * n)


def payload_at(r_m, payload_ref_kg, r_ref_m):
    """Constant-moment rule: m r = m_ref r_ref."""
    return payload_ref_kg * r_ref_m / r_m


# ------------------------------------------------------------------ gloves
def poisson_none(rate_total_per_month, months):
    return math.exp(-rate_total_per_month * months)


def inflow_through_hole(dp_Pa, area_m2, rho=1.2, Cd=0.6):
    v = math.sqrt(2 * abs(dp_Pa) / rho)
    return v, Cd * area_m2 * v


# ------------------------------------------------------------------ leak
def leak_coeff(pct_per_h, V_m3, dp_test, n):
    """C in Q = C dp^n (m3/s) from a leak of pct_per_h percent of V per hour at dp_test."""
    q = pct_per_h / 100.0 * V_m3 / 3600.0
    return q / dp_test ** n


def leak_flow(C, dp, n):
    return C * abs(dp) ** n


def pct_per_h(Q_m3_s, V_m3):
    return Q_m3_s * 3600.0 / V_m3 * 100.0


def decay_time_to(dp0, dp1, kappa, n):
    """Time for a closed cell to fall from dp0 to dp1 (Pa): d dp/dt = -kappa dp^n."""
    if n == 1.0:
        return math.log(dp0 / dp1) / kappa      # the limit n -> 1 is the exponential
    return (dp0 ** (1 - n) - dp1 ** (1 - n)) / ((1 - n) * kappa)


def decay_time_rk4(dp0, dp1, kappa, n, h=0.05):
    t, p = 0.0, dp0
    f = lambda q: -kappa * q ** n
    while p > dp1:
        k1 = f(p); k2 = f(p + 0.5 * h * k1); k3 = f(p + 0.5 * h * k2); k4 = f(p + h * k3)
        pn = p + h * (k1 + 2 * k2 + 2 * k3 + k4) / 6
        if pn <= dp1:
            return t + h * (p - dp1) / (p - pn)
        p, t = pn, t + h
    return t


def class_of(pct, uppers, names):
    for u, nme in zip(uppers, names):
        if pct <= u:
            return nme
    return "beyond " + names[-1]


# ------------------------------------------------------------------ air and heat
def exhaust_m3_s(V, ach):
    return V * ach / 3600.0


def heat_flow_needed(P_W, rho, cp, dT):
    return P_W / (rho * cp * dT)


def conc_after(C0, ach, t_s):
    return C0 * math.exp(-ach / 3600.0 * t_s)


# ------------------------------------------------------------------ filter as a source
def accumulated_activity(S_Bq_s, eta, lam, T_s):
    """A(T) = S eta (1 - exp(-lam T))/lam, constant feed to a capturing bed."""
    return S_Bq_s * eta * (1 - math.exp(-lam * T_s)) / lam


# ------------------------------------------------------------------ transfer
def dpte_transfer_Bq(s_Bq_cm2, d_mm, smear):
    area = math.pi / 4 * (d_mm / 10.0) ** 2
    return s_Bq_cm2 * area * smear


def open_port_Bq(C_Bq_m3, a_cm2, v, t_s):
    return C_Bq_m3 * a_cm2 * 1e-4 * v * t_s


# ------------------------------------------------------------------ availability and capacity
def avail(mtbf, mttr):
    return mtbf / (mtbf + mttr)


def prob_at_least(k, n, a):
    return sum(math.comb(n, j) * a ** j * (1 - a) ** (n - j) for j in range(k, n + 1))


def erlang_c(c, rho_total):
    """Probability of waiting in M/M/c with offered load a = lambda/mu = rho_total (< c)."""
    a = rho_total
    top = a ** c / math.factorial(c) * c / (c - a)
    return top / (sum(a ** k / math.factorial(k) for k in range(c)) + top)


def mean_wait(c, a, mu):
    """Mean wait in queue Wq = C(c,a) / (c mu - lambda), lambda = a mu."""
    return erlang_c(c, a) / (c * mu - a * mu)


# ------------------------------------------------------------------ wear-out (Weibull) for gloves
def weibull_eta_from_mean(mean, k):
    return mean / math.gamma(1.0 + 1.0 / k)


def weibull_F(T, eta, k):
    return 1.0 - math.exp(-((T / eta) ** k))


def age_replacement_rate(T, eta, k, n=4000):
    """Failures per unit time when an item is replaced at failure or at age T, whichever first:
    F(T) / integral_0^T S(t) dt  (renewal-reward)."""
    h = T / n
    integ = sum(math.exp(-(((i + 0.5) * h / eta) ** k)) for i in range(n)) * h
    return weibull_F(T, eta, k) / integ


def free_air_per_stroke_L(V_L, p_gauge_bar, p_ref_Pa):
    """Litres of free air one stroke of a V_L actuator draws at the gauge pressure (Chapter 56 rule)."""
    return V_L * (p_gauge_bar * 1e5 + p_ref_Pa) / p_ref_Pa


# ------------------------------------------------------------------ decontamination and access
def disc_over_point(R_m, d_m):
    """Unattenuated on-axis kerma of a uniform disc over the point-source value of the same activity:
    ln(1+x)/x with x = R^2/d^2."""
    x = (R_m / d_m) ** 2
    return math.log1p(x) / x


def disc_radius(area_m2):
    return math.sqrt(area_m2 / math.pi)


def kerma_decayed_integral(K0, lam_per_h, t_h):
    """Integral over t of K0 exp(-lam t): the kerma accumulated in a stay of t_h hours."""
    return K0 * (1 - math.exp(-lam_per_h * t_h)) / lam_per_h


def series_availability(avails):
    p = 1.0
    for a in avails:
        p *= a
    return p


def mean_service(batches, hours_each):
    return sum(b * h for b, h in zip(batches, hours_each)) / sum(batches)
