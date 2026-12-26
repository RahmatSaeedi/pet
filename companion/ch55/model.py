"""Chapter 55 model: decay bookkeeping for waste.  Pure functions, no I/O.

Every function is a closed form or a short loop; the chapter's lessons build each one
by hand first.  Times are in seconds unless a name says otherwise (_d days, _h hours,
_a years).  Activity concentrations are in Bq/g, volumes in litres or cubic metres as
the name says.  All levels that appear are INVENTED (register group waste),
never the level of a regulator."""
from __future__ import annotations

import math

LN2 = math.log(2.0)
DAY = 86400.0
YEAR = 365.25 * DAY


def lam(T_half_s: float) -> float:
    """Decay constant from a half-life: lambda = ln2 / T."""
    return LN2 / T_half_s


def factor(T_half_s: float, t_s: float) -> float:
    """Surviving fraction after t: 2^(-t/T)."""
    return 2.0 ** (-t_s / T_half_s)


def time_to_reduce(T_half_s: float, ratio: float) -> float:
    """Time for the activity to fall by a given ratio A0/A (>1): t = T log2(ratio)."""
    if ratio <= 1.0:
        return 0.0
    return T_half_s * math.log2(ratio)


def time_to_level(T_half_s: float, a0: float, a_limit: float) -> float:
    """Decay-in-storage time from a0 down to a_limit (same units)."""
    return time_to_reduce(T_half_s, a0 / a_limit)


def decade_time(T_half_s: float) -> float:
    """Time per factor of ten: ln(10) / lambda = T log2(10)."""
    return math.log(10.0) / lam(T_half_s)


def n_half_lives(ratio: float) -> float:
    return math.log2(ratio)


def sum_of_fractions(conc: dict, limit: dict, T: dict, t_s: float) -> float:
    """Sum over nuclides of C_i(t) / L_i, with C_i(t) = C_i(0) 2^(-t/T_i)."""
    return sum(conc[n] * factor(T[n], t_s) / limit[n] for n in conc)


def mix_time(conc: dict, limit: dict, T: dict, target: float = 1.0) -> float:
    """First time at which the sum of fractions is at or below target (bisection)."""
    if sum_of_fractions(conc, limit, T, 0.0) <= target:
        return 0.0
    lo, hi = 0.0, 1.0
    while sum_of_fractions(conc, limit, T, hi) > target:
        hi *= 2.0
        if hi > 1e5 * YEAR:
            raise ValueError("no solution within 1e5 years")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if sum_of_fractions(conc, limit, T, mid) > target:
            lo = mid
        else:
            hi = mid
    return hi


def dominant(conc: dict, limit: dict, T: dict, t_s: float) -> str:
    """Nuclide with the largest fraction C_i/L_i at t."""
    return max(conc, key=lambda n: conc[n] * factor(T[n], t_s) / limit[n])


def daughter_ratio(T_parent_s: float, T_daughter_s: float, t_s: float) -> float:
    """A_d/A_p for a daughter fed only by the parent, none at t = 0, branch 1.
    A_d/A_p = lam_d / (lam_d - lam_p) (1 - exp(-(lam_d - lam_p) t))."""
    lp, ld = lam(T_parent_s), lam(T_daughter_s)
    return ld / (ld - lp) * (1.0 - math.exp(-(ld - lp) * t_s))


def tank_activity_filling(S_Bq_s: float, T_half_s: float, t_fill_s: float) -> float:
    """Activity in a tank filled at a constant activity inflow S (Bq/s) for t_fill,
    with decay throughout: A = S (1 - exp(-lam t)) / lam."""
    L = lam(T_half_s)
    return S_Bq_s * (1.0 - math.exp(-L * t_fill_s)) / L


def tank_activity_filling_numeric(S_Bq_s: float, T_half_s: float, t_fill_s: float, n: int = 20000) -> float:
    """The same, by a midpoint exponential step (exact per step for constant S)."""
    L = lam(T_half_s)
    dt = t_fill_s / n
    e = math.exp(-L * dt)
    a = 0.0
    for _ in range(n):
        a = a * e + S_Bq_s * (1.0 - e) / L
    return a


def n_tanks(t_hold_s: float, t_fill_s: float) -> int:
    """Tanks needed for continuous service: one filling, enough holding, one spare
    for discharge is NOT counted here; the count is ceil(hold / fill) + 1."""
    return int(math.ceil(t_hold_s / t_fill_s - 1e-12)) + 1


def hold_time_for_tank(c_end_fill: float, c_limit: float, T_half_s: float) -> float:
    """Hold after isolation until the concentration reaches c_limit."""
    return time_to_level(T_half_s, c_end_fill, c_limit)


def compaction_concentration(c_before: float, vrf: float) -> float:
    """Compaction removes void, not activity: concentration per unit volume rises by VRF.
    (Specific activity per unit MASS is unchanged because mass is unchanged.)"""
    return c_before * vrf


def drums_per_year(bags_per_week: float, bag_L: float, vrf: float, drum_L: float,
                   fill: float, weeks: float) -> float:
    return bags_per_week * bag_L * weeks / vrf / (drum_L * fill)


def resin_activity(rate_Bq_s: float, T_half_s: float, t_s: float) -> float:
    """Activity on a resin bed fed at a constant capture rate (Bq/s) with decay:
    A = R (1 - exp(-lam t)) / lam; for lam t << 1 this is R t."""
    L = lam(T_half_s)
    return rate_Bq_s * (1.0 - math.exp(-L * t_s)) / L


def air_kerma_rate_1m(gamma_K_uGy_m2_per_MBq_h: float, A_MBq: float, r_m: float = 1.0) -> float:
    """Unshielded point-source air kerma rate in uGy/h (inverse square)."""
    return gamma_K_uGy_m2_per_MBq_h * A_MBq / (r_m * r_m)


def clearance_concentration(dose_criterion: float, dose_per_unit: float) -> float:
    """Concentration whose dose equals the criterion in a LINEAR pathway model."""
    return dose_criterion / dose_per_unit


def decision_upper(measured: float, rel_unc: float, k: float) -> float:
    """One-sided upper bound used to decide release: measured (1 + k u)."""
    return measured * (1.0 + k * rel_unc)


def t_sensitivity_a0(T_half_s: float, rel_a0: float) -> float:
    """dt for a relative change in A0: t = T log2(A0/L)  =>  dt = T/ln2 * dA0/A0."""
    return T_half_s / LN2 * rel_a0


def stock(S_per_s: float, T_half_s: float, t_s: float) -> float:
    """Stock after t of a steady inflow with decay, empty at the start: the tank equation again."""
    return tank_activity_filling(S_per_s, T_half_s, t_s)


def tank_with_batches(A_batch: float, T_half_s: float, arrival_s, t_close_s: float) -> float:
    """Activity at the moment of closing when equal batches arrive at given times."""
    return sum(A_batch * factor(T_half_s, t_close_s - t) for t in arrival_s)


def cylinder_over_point(R: float, H: float, d: float, mu: float = 0.0, n: int = 24) -> float:
    """Field at mid-height, distance d from the AXIS of a uniform cylinder, over the field of
    the same activity as a bare point on the axis.  mu: attenuation in the waste, 1/m; uncollided."""
    import numpy as np
    x, w = np.polynomial.legendre.leggauss(n)
    rr, wr = 0.5 * R * (x + 1), 0.5 * R * w
    zz, wz = 0.25 * H * (x + 1), 0.25 * H * w
    ph, wp = 0.5 * math.pi * (x + 1), 0.5 * math.pi * w
    s = 0.0
    for r, a in zip(rr, wr):
        for z, b in zip(zz, wz):
            for p, c_ in zip(ph, wp):
                X, Y = r * math.cos(p), r * math.sin(p)
                dx, dy = d - X, -Y
                L2 = dx * dx + dy * dy + z * z
                f = 1.0 / L2
                if mu > 0.0:
                    A = dx * dx + dy * dy
                    B = X * dx + Y * dy
                    t = (-B + math.sqrt(B * B - A * (r * r - R * R))) / A
                    f *= math.exp(-mu * min(t, 1.0) * math.sqrt(L2))
                s += a * b * c_ * r * f
    return s * 4.0 / (math.pi * R * R * H) * d * d


def air_kerma_constant(lines, E_MeV_tab, mu_tab) -> float:
    r"""Air-kerma-rate constant at 1 m, in uGy m^2/(MBq h): Gamma_K = sum y E (mu_en/rho)_air(E) / (4 pi),
    with (mu_en/rho)_air log-log interpolated in the NIST table.  `lines` is a list of (E_keV, y per decay).
    This is Chapter 32's method re-implemented (its Co-60 value is reproduced in l_solid.py before use)."""
    s = 0.0
    for E_keV, y in lines:
        E = E_keV / 1.0e3
        mu = math.exp(_loglog(E, E_MeV_tab, mu_tab))
        s += y * E * mu
    return s / (4.0 * math.pi * 1.0e4) * 1.602176634e-13 * 1.0e3 * 1.0e6 * 3600.0 * 1.0e6


def _loglog(E, Etab, mutab) -> float:
    """ln of the log-log interpolated table value at E (no extrapolation beyond the table)."""
    lE = math.log(E)
    for i in range(len(Etab) - 1):
        if Etab[i] <= E <= Etab[i + 1]:
            a, b = math.log(Etab[i]), math.log(Etab[i + 1])
            fa, fb = math.log(mutab[i]), math.log(mutab[i + 1])
            return fa + (fb - fa) * (lE - a) / (b - a)
    raise ValueError("energy outside the table")


# [start: single]
def single_arrivals(A_each: float, T_half_s: float, gap_s: float, n: int, after_s: float = 0.0) -> float:
    """Activity in the store `after_s` after the n-th equal item came in, one item every gap_s."""
    return sum(A_each * factor(T_half_s, i * gap_s + after_s) for i in range(n))
# [end: single]


def mean_after_arrival(A_each: float, T_half_s: float, gap_s: float, n: int, steps: int = 4000) -> float:
    """Mean over the gap that follows the n-th arrival, by the midpoint rule."""
    return sum(single_arrivals(A_each, T_half_s, gap_s, n, (j + 0.5) * gap_s / steps) for j in range(steps)) / steps


def sphere_over_point_1m(R: float, d: float) -> float:
    """Field at distance d from the centre of a uniform ball (no absorption), over the field of the
    same activity as a bare point one metre away.  d may be smaller or larger than R."""
    return 3.0 / (4.0 * R ** 3) * (2.0 * R + (R * R - d * d) / d * math.log((R + d) / abs(R - d)))


def build_up_share(x: float) -> float:
    """Share of everything that came in which is still there: (1 - e^-x) / x, x = lambda t."""
    return -math.expm1(-x) / x


def powerlaw_integral(ts, ps) -> float:
    """Integral of P(t) with P a power of t between neighbouring points."""
    s = 0.0
    for a, b, pa, pb in zip(ts, ts[1:], ps, ps[1:]):
        q = math.log(pb / pa) / math.log(b / a)
        s += pa * a * math.log(b / a) if abs(q + 1) < 1e-9 else pa / a ** q * (b ** (q + 1) - a ** (q + 1)) / (q + 1)
    return s


def drum_photons(R, H, rho_g_cm3, dists, E_tab, mu_tab, air_E, air_muen, z_over_a, n, seed, E0=0.511):
    """Air kerma beside a uniform cylinder, over that of a bare point on its axis, with Compton scatter.

    Photons of E0 (MeV) start uniformly in the cylinder; at the start and at every collision the
    expected contribution to each point at mid-height is added (next-event estimate).  Scattering is
    Klein-Nishina on free electrons; the rest of mu is taken as absorption.  No wall, nothing outside.
    Returns {d: (uncollided, se, total, se)}."""
    import numpy as np
    rng = np.random.default_rng(seed)
    lE, lm = np.log(np.array(E_tab)), np.log(np.array(mu_tab))
    lA, la = np.log(np.array(air_E)), np.log(np.array(air_muen))
    mu = lambda E: np.exp(np.interp(np.log(E), lE, lm)) * rho_g_cm3 * 100.0                # 1/m
    ker = lambda E: E * np.exp(np.interp(np.log(E), lA, la))
    k0 = ker(np.array([E0]))[0]
    re2, NA, me = 7.9407877e-26, 6.02214076e23, 0.51099895                                 # cm2, 1/mol, MeV

    def kn_total(E):
        a = E / me
        t = 1 + 2 * a
        return 2 * math.pi * re2 * ((1 + a) / a ** 2 * (2 * (1 + a) / t - np.log(t) / a) + np.log(t) / (2 * a) - (1 + 3 * a) / t ** 2)

    def kn_diff(E, c):
        P = 1 / (1 + E / me * (1 - c))
        return 0.5 * re2 * P * P * (P + 1 / P - 1 + c * c), P

    def path(x, y, z, ux, uy, uz):
        A = np.maximum(ux * ux + uy * uy, 1e-14)
        B = x * ux + y * uy
        t = (-B + np.sqrt(np.maximum(B * B - A * (x * x + y * y - R * R), 0.0))) / A
        with np.errstate(divide="ignore"):
            tz = np.where(np.abs(uz) > 1e-12, (np.copysign(H / 2, uz) - z) / np.where(np.abs(uz) > 1e-12, uz, 1.0), np.inf)
        return np.maximum(np.minimum(t, tz), 0.0)

    r, p = R * np.sqrt(rng.random(n)), 2 * math.pi * rng.random(n)
    x, y, z = r * np.cos(p), r * np.sin(p), H * (rng.random(n) - 0.5)
    c, f = 2 * rng.random(n) - 1, 2 * math.pi * rng.random(n)
    s = np.sqrt(1 - c * c)
    ux, uy, uz = s * np.cos(f), s * np.sin(f), c
    E, w = np.full(n, E0), np.ones(n)
    first = {d: None for d in dists}
    tot = {d: np.zeros(n) for d in dists}
    idx = np.arange(n)
    for step in range(12):
        for d in dists:
            dx, dy, dz = d - x, -y, -z
            L = np.sqrt(dx * dx + dy * dy + dz * dz)
            vx, vy, vz = dx / L, dy / L, dz / L
            if step == 0:
                g, Eo = np.full(len(x), 1 / (4 * math.pi)), E
            else:
                q, P = kn_diff(E, np.clip(ux * vx + uy * vy + uz * vz, -1, 1))
                g, Eo = q / kn_total(E), E * P
            v = w * g * np.exp(-mu(Eo) * path(x, y, z, vx, vy, vz)) / (L * L) * ker(Eo) / k0 * 4 * math.pi * d * d
            if step == 0:
                first[d] = v.copy()
            tot[d][idx] += v
        if step:                                                # choose the scattered direction
            m_ = len(x)
            c = np.empty(m_)
            todo = np.arange(m_)
            while len(todo):
                t = 2 * rng.random(len(todo)) - 1
                q, _ = kn_diff(E[todo], t)
                ok = rng.random(len(todo)) * re2 < q
                c[todo[ok]] = t[ok]
                todo = todo[~ok]
            f = 2 * math.pi * rng.random(m_)
            s = np.sqrt(1 - c * c)
            h = np.sqrt(np.maximum(1 - uz * uz, 1e-14))
            nx = s * (ux * uz * np.cos(f) - uy * np.sin(f)) / h + ux * c
            ny = s * (uy * uz * np.cos(f) + ux * np.sin(f)) / h + uy * c
            nz = -h * s * np.cos(f) + uz * c
            E = E / (1 + E / me * (1 - c))
            nr = np.sqrt(nx * nx + ny * ny + nz * nz)
            ux, uy, uz = nx / nr, ny / nr, nz / nr
        M = mu(E)
        T = path(x, y, z, ux, uy, uz)
        inside = -np.expm1(-M * T)                              # forced collision, weight carries the chance
        t = -np.log1p(-rng.random(len(x)) * inside) / M
        x, y, z = x + ux * t, y + uy * t, z + uz * t
        w = w * inside * np.minimum(1.0, kn_total(E) * NA * z_over_a * rho_g_cm3 * 100.0 / M)
        keep = (w > 1e-5) & (E > 0.012)
        x, y, z, ux, uy, uz, E, w, idx = (q[keep] for q in (x, y, z, ux, uy, uz, E, w, idx))
        if not len(x):
            break
    se = lambda v: float(v.std(ddof=1) / math.sqrt(n))
    return {d: (float(first[d].mean()), se(first[d]), float(tot[d].mean()), se(tot[d])) for d in dists}
