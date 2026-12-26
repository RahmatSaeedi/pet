r"""Chapter 61 model: pure functions for packaging, classification arithmetic and the logistics of a
decaying product.  Nothing here reads a file and NOTHING HERE IS A LIMIT OR A REGULATORY VALUE.
Every function is arithmetic on numbers the caller passes in; the callers (lesson programs) take
their inputs from the register groups logi61 and ds10 (tag c), from the book's nuclear data (tag a)
and from published keys of Chapters 30, 32 and 34 (tag m there).  Raw strings only."""
from __future__ import annotations

import hashlib
import itertools
import math

LN2 = math.log(2.0)


# --------------------------------------------------------------------------- decay clock
def lam_per_min(half_life_s: float) -> float:
    """Decay constant in 1/min from a half-life in seconds."""
    return LN2 / (half_life_s / 60.0)


def surv(t_min: float, lam: float) -> float:
    return math.exp(-lam * t_min)


def overfill(t_min: float, lam: float) -> float:
    """Factor by which activity must be loaded to arrive with one unit after t_min."""
    return math.exp(lam * t_min)


def time_for_overfill(f: float, lam: float) -> float:
    """Minutes after which the overfill factor reaches f."""
    return math.log(f) / lam


# --------------------------------------------------------------------------- classroom Q model
def q_external_MBq(gammaK: float, D_ref_Sv: float, t_h: float, d_m: float, H_per_K: float = 1.0) -> float:
    """Activity (MBq) whose unshielded point-source field gives D_ref in t_h hours at d_m metres.
    gammaK in uGy m2/(MBq h); D_ref in Sv; H_per_K converts air kerma to the dose quantity."""
    D_uGy = D_ref_Sv * 1.0e6 / H_per_K
    return D_uGy * d_m * d_m / (gammaK * t_h)


def q_inhalation_MBq(D_ref_Sv: float, V_m3: float, f_release: float, B_m3_h: float,
                     t_h: float, e_Sv_per_Bq: float) -> float:
    """Activity (MBq) whose released fraction, diluted in V_m3 and breathed at B_m3_h for t_h hours,
    gives D_ref.  intake = A f (B t / V); dose = intake e."""
    A_Bq = D_ref_Sv * V_m3 / (f_release * B_m3_h * t_h * e_Sv_per_Bq)
    return A_Bq / 1.0e6


def a_pair(q_ext: float, q_inh: float):
    """Classroom A1-like (external route only: no dispersal) and A2-like (smallest of both routes)."""
    a1 = q_ext
    a2 = min(q_ext, q_inh)
    return a1, a2, ("external" if q_ext <= q_inh else "inhalation")


def mixture_ratio(activities, a_values) -> float:
    """Sum of activity over its A-like value: the fraction of 'one A-value' a mixture occupies."""
    return sum(a / v for a, v in zip(activities, a_values))


# --------------------------------------------------------------------------- dose rate and TI
def point_rate_uGy_h(gammaK: float, A_MBq: float, r_m: float, T: float = 1.0) -> float:
    """Air kerma rate of a point source behind transmission T at distance r (uGy/h)."""
    return gammaK * A_MBq * T / (r_m * r_m)


def transmission(mu_per_cm: float, x_mm: float) -> float:
    """Narrow-beam transmission exp(-mu x): a LOWER bound of the shielded dose rate (no build-up)."""
    return math.exp(-mu_per_cm * x_mm / 10.0)


def disc_axis_rate_uGy_h(gammaK: float, A_MBq: float, a_m: float, z_m: float) -> float:
    """Axial rate of an isotropic uniform disc of radius a at height z (no self-absorption):
    K = gammaK A / a^2 ln(1 + a^2/z^2); tends to gammaK A / z^2 for a << z."""
    return gammaK * A_MBq / (a_m * a_m) * math.log(1.0 + a_m * a_m / (z_m * z_m))


def line_of_points_rate(gammaK: float, A_each: float, n: int, pitch_m: float, r_perp_m: float) -> float:
    """Rate at distance r_perp from a row of n equal point sources on a line, measured opposite the
    middle of the row."""
    tot = 0.0
    for i in range(n):
        s = (i - (n - 1) / 2.0) * pitch_m
        tot += gammaK * A_each / (s * s + r_perp_m * r_perp_m)
    return tot


def transport_index(rate_mSv_h_at_1m: float) -> float:
    """TI as DEFINED in the teaching text: 100 times the largest dose rate (mSv/h) at 1 m."""
    return 100.0 * rate_mSv_h_at_1m


def category_index(surface_mSv_h: float, TI: float, surface_bounds, TI_bounds) -> int:
    """Index (0..3) of the classroom category: the HIGHER of the surface index and the TI index.
    An index is the number of bounds strictly exceeded."""
    si = sum(1 for b in surface_bounds if surface_mSv_h > b)
    ti = sum(1 for b in TI_bounds if TI > b)
    return max(si, ti)


# --------------------------------------------------------------------------- routes
def tour_arrivals(order, from_campus, between, service_min):
    """Arrival minutes along a tour: campus -> order[0] -> order[1] ... service_min spent at each
    stop before leaving."""
    t, out, prev = 0.0, [], None
    for k in order:
        t += from_campus[k] if prev is None else between[prev][k]
        out.append(t)
        t += service_min
        prev = k
    return out


def shipped_activity(order, demands, arrivals, lam):
    """Sum over stops of demand x exp(lam x arrival): the activity that must leave the campus."""
    return sum(demands[k] * math.exp(lam * t) for k, t in zip(order, arrivals))


def best_order(stops, demands, from_campus, between, service_min, lam):
    """Exhaustive search of all orders; returns the best order, its cost and the full list."""
    rows = []
    for perm in itertools.permutations(stops):
        arr = tour_arrivals(perm, from_campus, between, service_min)
        rows.append((shipped_activity(perm, demands, arr, lam), arr[-1], perm))
    rows.sort()
    return rows


def exchange_index(demand: float, d_min: float, lam: float) -> float:
    """Adjacent-exchange index w = A / (1 - exp(-lam d)); stops are served in decreasing w when
    the duration d of a stop does not depend on its neighbours."""
    return demand / (1.0 - math.exp(-lam * d_min))


# --------------------------------------------------------------------------- fleet
def first_fit_decreasing(durations, capacity):
    """Pack tour durations into vans of one capacity (minutes); returns a list of lists."""
    bins = []
    for d in sorted(durations, reverse=True):
        for b in bins:
            if sum(b) + d <= capacity + 1e-9:
                b.append(d)
                break
        else:
            bins.append([d])
    return bins


def binom_at_least(n: int, k: int, p: float) -> float:
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


def poisson_quantile(mean: float, q: float) -> int:
    """Smallest n with P(X <= n) >= q for X ~ Poisson(mean)."""
    s, k, term = 0.0, 0, math.exp(-mean)
    while True:
        s += term
        if s >= q:
            return k
        k += 1
        term *= mean / k


def poisson_cdf(mean: float, n: int) -> float:
    s, term = 0.0, math.exp(-mean)
    for k in range(n + 1):
        s += term
        term *= mean / (k + 1)
    return s


# --------------------------------------------------------------------------- air
def breakeven_km(f_road, f_air, v_road, v_air) -> float:
    """Distance (km) beyond which a mode with larger fixed time but higher speed arrives first."""
    return (f_air - f_road) / (60.0 / v_road - 60.0 / v_air)


def trip_min(d_km, f_min, v_km_h) -> float:
    return f_min + 60.0 * d_km / v_km_h


# --------------------------------------------------------------------------- driver dose
def trip_dose_uGy(gammaK, A0_MBq, T_shield, d_m, trip_min_, lam_per_min_) -> float:
    """Air kerma accumulated during a trip: integral of gammaK A0 T e^{-lam t}/d^2 dt (uGy)."""
    lam_h = lam_per_min_ * 60.0
    t_h = trip_min_ / 60.0
    return gammaK * A0_MBq * T_shield / (d_m * d_m) * (1.0 - math.exp(-lam_h * t_h)) / lam_h


def mean_activity_fraction(trip_min_, lam_per_min_) -> float:
    x = lam_per_min_ * trip_min_
    return (1.0 - math.exp(-x)) / x


# --------------------------------------------------------------------------- spill
def spill_area_m2(V_mL, film_mm) -> float:
    return (V_mL * 1.0e-6) / (film_mm * 1.0e-3)


def disc_radius_m(area_m2) -> float:
    return math.sqrt(area_m2 / math.pi)


# --------------------------------------------------------------------------- backup supply
def lost_slots(arrival_min, first_slot_min, slot_min, n_patients) -> int:
    """Number of patient slots that start before the backup arrives."""
    lost = 0
    for k in range(n_patients):
        if first_slot_min + k * slot_min < arrival_min:
            lost += 1
    return lost


def p_both_fail(p1, p2, beta) -> float:
    """Probability both supplies fail on a day: independent part plus a common-cause fraction beta
    of the smaller probability (a beta-factor form, a teaching model)."""
    return (1.0 - beta) * p1 * p2 + beta * min(p1, p2)


# --------------------------------------------------------------------------- custody
def record_line(i: int, sender: str, receiver: str, t_s: float, A_MBq: float) -> str:
    return f"{i}|{sender}|{receiver}|{t_s:.0f}|{A_MBq:.1f}"


def hash_chain(lines, bits=256):
    """Chain digest: h_i = SHA-256(h_{i-1} || line_i), truncated to `bits` for display."""
    prev, out = "genesis", []
    for ln in lines:
        d = hashlib.sha256((prev + "#" + ln).encode("utf-8")).hexdigest()
        prev = d
        out.append(int(d, 16) >> (256 - bits))
    return out


def reconcile_z(A_meas, A_sent, dt_min, lam, u_rel_each_end, sigma_t_min) -> float:
    """Standardised difference between the recorded activity at the receiver and the decay-corrected
    expectation from the sender's record."""
    A_exp = A_sent * math.exp(-lam * dt_min)
    u_rel = math.sqrt(2.0 * u_rel_each_end ** 2 + (lam * sigma_t_min) ** 2)
    return (A_meas - A_exp) / (A_exp * u_rel)


def p_false_flag(k: float) -> float:
    """Probability that a correct record shows |z| > k for a normal z."""
    return math.erfc(k / math.sqrt(2.0))
