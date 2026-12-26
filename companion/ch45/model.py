"""Chapter 45 model: pure functions for structural dynamics and seismic methods.

Everything is plain mathematics on teaching inputs (register group st, tag c,
A-880 ... A-892). Nothing here is a limit, a design value or an adequacy claim.
SI units throughout (N, kg, m, s); accelerations in m/s2 unless a name says g.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.linalg import eigh, expm

G = 9.81


# ------------------------------------------------------------ ground motion
def kt_shape(f, fg, zg):
    """Filtered-noise (soil-filter) shape of an acceleration spectrum, unit white
    input: S(f) = (1 + 4 zg^2 r^2) / ((1 - r^2)^2 + 4 zg^2 r^2), r = f / fg."""
    r2 = (f / fg) ** 2
    return (1.0 + 4.0 * zg ** 2 * r2) / ((1.0 - r2) ** 2 + 4.0 * zg ** 2 * r2)


def envelope(t, t_rise, t_flat, t_end):
    """Rise as a quadratic, flat, then linear decay to zero at t_end."""
    e = np.ones_like(t)
    m1 = t < t_rise
    e[m1] = (t[m1] / t_rise) ** 2
    m3 = t > t_flat
    e[m3] = np.clip((t_end - t[m3]) / (t_end - t_flat), 0.0, 1.0)
    return e


def synth_motion(p, pga, seed=None):
    """Sum of n_comp harmonics with random phases and jittered frequencies.
    Returns (t, a) with max |a| = pga (same unit as pga)."""
    rng = np.random.default_rng(p["seed"] if seed is None else seed)
    n = int(round(p["duration_s"] / p["dt_s"])) + 1
    t = np.arange(n) * p["dt_s"]
    nc = int(p["n_comp"])
    df = (p["f_hi_Hz"] - p["f_lo_Hz"]) / nc
    f = p["f_lo_Hz"] + (np.arange(nc) + rng.random(nc)) * df
    amp = np.sqrt(2.0 * kt_shape(f, p["f_g_Hz"], p["zeta_g"]) * df)
    ph = rng.random(nc) * 2.0 * math.pi
    a = np.zeros(n)
    for fk, ak, pk in zip(f, amp, ph):
        a += ak * np.cos(2.0 * math.pi * fk * t + pk)
    a *= envelope(t, p["t_rise_s"], p["t_flat_s"], p["duration_s"])
    a *= pga / np.max(np.abs(a))
    return t, a


# ------------------------------------------------------------ SDOF response
def _coeffs(omega, zeta, dt):
    """Exact one-step coefficients for a piecewise-linear base acceleration.
    State z = (u, v), u'' + 2 zeta omega u' + omega^2 u = -a_g(t):
    z1 = P z0 + qa a0 + qb a1."""
    F = np.array([[0.0, 1.0], [-omega ** 2, -2.0 * zeta * omega]])
    M = np.zeros((4, 4))
    M[:2, :2] = F
    M[:2, 2] = [0.0, -1.0]
    M[2, 3] = 1.0
    E = expm(M * dt)
    P = E[:2, :2]
    qa = E[:2, 2] - E[:2, 3] / dt
    qb = E[:2, 3] / dt
    return P, qa, qb


def sdof_history(acc, dt, omega, zeta):
    """Relative displacement u(t) and velocity v(t) of a unit-mass oscillator
    whose support has acceleration `acc` (piecewise linear between samples)."""
    P, qa, qb = _coeffs(omega, zeta, dt)
    p11, p12, p21, p22 = P[0, 0], P[0, 1], P[1, 0], P[1, 1]
    a1_, a2_, b1_, b2_ = qa[0], qa[1], qb[0], qb[1]
    n = len(acc)
    u = np.zeros(n)
    v = np.zeros(n)
    uu = vv = 0.0
    for i in range(n - 1):
        x0, x1 = acc[i], acc[i + 1]
        un = p11 * uu + p12 * vv + a1_ * x0 + b1_ * x1
        vn = p21 * uu + p22 * vv + a2_ * x0 + b2_ * x1
        uu, vv = un, vn
        u[i + 1] = uu
        v[i + 1] = vv
    return u, v


def sdof_fast(acc, dt, omega, zeta):
    """Same exact recurrence as `sdof_history`, run as a linear filter (fast).
    Starts from rest at the first sample, as `sdof_history` does."""
    from scipy.signal import lfilter
    P, qa, qb = _coeffs(omega, zeta, dt)
    acc = np.asarray(acc, float)
    den = [1.0, -(P[0, 0] + P[1, 1]), P[0, 0] * P[1, 1] - P[0, 1] * P[1, 0]]
    adj = np.array([[-P[1, 1], P[0, 1]], [P[1, 0], -P[0, 0]]])
    b1, b0 = qa + adj @ qb, adj @ qa
    x, y = qb * acc[0], []
    imp = np.zeros(len(acc))
    imp[0] = 1.0
    for i in range(2):
        y.append(lfilter([qb[i], b1[i], b0[i]], den, acc) - lfilter([x[i], adj[i] @ x], den, imp))
    return y[0], y[1]


def abs_acc(acc, dt, omega, zeta):
    """Absolute acceleration history of an oscillator on a shaking support."""
    u, v = sdof_fast(acc, dt, omega, zeta)
    return -(2.0 * zeta * omega * v + omega ** 2 * u)


def sdof_peaks(acc, dt, omega, zeta):
    """(max |u|, max |v|, max |absolute acceleration|) of the oscillator."""
    u, v = sdof_history(acc, dt, omega, zeta)
    ab = -(2.0 * zeta * omega * v + omega ** 2 * u)
    return float(np.max(np.abs(u))), float(np.max(np.abs(v))), float(np.max(np.abs(ab)))


def response_spectrum(acc, dt, periods, zeta):
    """Columns: period, Sd, Sv=omega Sd, Sa=omega^2 Sd (pseudo-acceleration),
    true peak absolute acceleration."""
    rows = []
    for T in periods:
        w = 2.0 * math.pi / T
        sd, _, sab = sdof_peaks(acc, dt, w, zeta)
        rows.append((T, sd, w * sd, w * w * sd, sab))
    return np.array(rows)


def duhamel_peak(acc, dt, omega, zeta):
    """Peak |u| from the Duhamel integral, trapezoid rule on the sample grid:
    u(t) = -(1/wd) int a(tau) exp(-zeta w (t - tau)) sin(wd (t - tau)) dtau."""
    wd = omega * math.sqrt(1.0 - zeta ** 2)
    n = len(acc)
    tt = np.arange(n) * dt
    h = np.exp(-zeta * omega * tt) * np.sin(wd * tt) / wd
    full = np.convolve(acc, h)[:n] * dt
    # trapezoid correction: the end weights are half
    full -= 0.5 * dt * (acc * h[0] + acc[0] * h)
    return float(np.max(np.abs(full)))


def harmonic_amp(r, zeta):
    """|u| / (a0 / w^2) for base acceleration a0 cos(wt) and r = w / w_n."""
    return 1.0 / math.sqrt((1.0 - r * r) ** 2 + (2.0 * zeta * r) ** 2)


def transmissibility(r, zeta):
    """Absolute-acceleration amplitude of the mass over the support amplitude."""
    return math.sqrt((1.0 + (2.0 * zeta * r) ** 2) / ((1.0 - r * r) ** 2 + (2.0 * zeta * r) ** 2))


def log_decrement(u1, u2):
    return math.log(u1 / u2)


def zeta_from_delta(delta):
    return delta / math.sqrt(4.0 * math.pi ** 2 + delta ** 2)


# ------------------------------------------------------------ MDOF
def shear_matrices(m, k):
    m = np.asarray(m, float)
    k = np.asarray(k, float)
    n = len(m)
    K = np.zeros((n, n))
    for i in range(n):
        K[i, i] += k[i]
        if i + 1 < n:
            K[i, i] += k[i + 1]
            K[i, i + 1] -= k[i + 1]
            K[i + 1, i] -= k[i + 1]
    return np.diag(m), K


def modes(M, K):
    """Frequencies (rad/s), mass-normalised shapes (phi^T M phi = I)."""
    w2, ph = eigh(K, M)
    w = np.sqrt(w2)
    # sign convention: top component positive
    for i in range(ph.shape[1]):
        if ph[-1, i] < 0:
            ph[:, i] = -ph[:, i]
    return w, ph


def participation(M, ph, r=None):
    """Participation factors Gam_i = phi_i^T M r (mass-normalised shapes) and
    effective modal masses Gam_i^2; their sum is the total mass r^T M r."""
    n = M.shape[0]
    r = np.ones(n) if r is None else r
    Gam = ph.T @ M @ r
    return Gam, Gam ** 2


def cqc_rho(ri, zi, zj, w_i, w_j):
    """Correlation coefficient of two modal responses (closed form, quoted)."""
    r = w_j / w_i
    num = 8.0 * math.sqrt(zi * zj) * (zi + r * zj) * r ** 1.5
    den = (1.0 - r * r) ** 2 + 4.0 * zi * zj * r * (1.0 + r * r) + 4.0 * (zi * zi + zj * zj) * r * r
    return num / den


def rho_white_noise(w_i, w_j, zi, zj, n=400001, span=8.0):
    """Correlation coefficient of the displacement responses of two oscillators
    to the same stationary white excitation, by numerical integration of
    H_i H_j* over frequency (the DEFINITION of the CQC coefficient)."""
    w = np.linspace(1e-6, span * max(w_i, w_j), n)
    Hi = 1.0 / (w_i ** 2 - w ** 2 + 2j * zi * w_i * w)
    Hj = 1.0 / (w_j ** 2 - w ** 2 + 2j * zj * w_j * w)
    sij = np.trapezoid((Hi * np.conj(Hj)).real, w)
    sii = np.trapezoid(np.abs(Hi) ** 2, w)
    sjj = np.trapezoid(np.abs(Hj) ** 2, w)
    return sij / math.sqrt(sii * sjj)


def combine(vals, rho=None, rule="SRSS"):
    v = np.asarray(vals, float)
    if rule == "ABS":
        return float(np.sum(np.abs(v)))
    if rule == "SRSS":
        return float(math.sqrt(np.sum(v * v)))
    n = len(v)
    s = 0.0
    for i in range(n):
        for j in range(n):
            s += v[i] * rho[i][j] * v[j]
    return float(math.sqrt(s))


def modal_histories(acc, dt, w, zeta):
    """Per mode: q(t) and q'(t) of q'' + 2 z w q' + w^2 q = -a (unit participation)."""
    out = []
    for wi in w:
        out.append(sdof_history(acc, dt, wi, zeta))
    return out


# ------------------------------------------------------------ damping
def rayleigh(w1, w2, z1, z2):
    """C = a0 M + a1 K with prescribed damping at w1 and w2."""
    A = np.array([[1.0 / (2 * w1), w1 / 2], [1.0 / (2 * w2), w2 / 2]])
    a0, a1 = np.linalg.solve(A, np.array([z1, z2]))
    return float(a0), float(a1)


def rayleigh_zeta(a0, a1, w):
    return a0 / (2.0 * w) + a1 * w / 2.0


def hyst_equiv_zeta(dE, Es):
    """Equivalent viscous ratio from the energy dissipated per cycle dE and the
    peak strain energy Es: zeta = dE / (4 pi Es)."""
    return dE / (4.0 * math.pi * Es)


def eqz_ep(mu):
    """Equivalent viscous ratio of an elastic-perfectly-plastic loop cycled to
    ductility mu >= 1: dE = 4 Fy uy (mu - 1), Es = Fy uy mu / 2."""
    if mu <= 1.0:
        return 0.0
    dE = 4.0 * (mu - 1.0)
    Es = 0.5 * mu
    return hyst_equiv_zeta(dE, Es)


# ------------------------------------------------------------ elastoplastic SDOF
def ep_peak(acc, dt, omega, zeta, fy_over_m, nsub=5):
    """Peak |u| and peak displacement ductility of an elastic-perfectly-plastic
    oscillator u'' + 2 zeta w u' + f(u) = -a_g, unit mass, initial
    stiffness w^2, yield force fy_over_m. Central difference, nsub
    sub-steps per sample, the support acceleration linear between
    samples. Returns (max|u|, max|u|/uy)."""
    h = dt / nsub
    k = omega ** 2
    c = 2.0 * zeta * omega
    uy = fy_over_m / k
    n = len(acc)
    ag = np.interp(np.arange((n - 1) * nsub + 1) * h, np.arange(n) * dt, acc)
    u_prev = 0.5 * h * h * (-ag[0])  # v0 = 0, f0 = 0
    u = 0.0
    f = 0.0
    umax = 0.0
    for i in range(len(ag) - 1):
        un = ((2.0 * u - u_prev * (1.0 - 0.5 * c * h)
               + h * h * (-ag[i] - f)) / (1.0 + 0.5 * c * h))
        f = max(-fy_over_m, min(fy_over_m, f + k * (un - u)))
        u_prev, u = u, un
        if abs(u) > umax:
            umax = abs(u)
    return umax, umax / uy


# ------------------------------------------------------------ SSI (column-of-soil model)
def soil_G(rho, vs):
    return rho * vs * vs


def k_horizontal(Gs, R, H):
    """Shear stiffness of a soil column of area pi R^2 and depth H: G A / H."""
    return Gs * math.pi * R * R / H


def constrained_modulus(Gs, nu):
    return 2.0 * Gs * (1.0 - nu) / (1.0 - 2.0 * nu)


def k_rocking(Gs, nu, R, H):
    """Independent vertical columns under a rigid circular footing: M I / H."""
    I = math.pi * R ** 4 / 4.0
    return constrained_modulus(Gs, nu) * I / H


def period_ssi(T, k, h, ks, kth):
    return T * math.sqrt(1.0 + k / ks + k * h * h / kth)


def ssi_matrices(m, mf, Jf, h, k, c, ks, cs, kth, cth):
    """Mass, damping, stiffness of the three-coordinate model (y, x, th): y is
    the absolute displacement of the structure mass at height h, x the base
    translation, th the base rotation. The structure spring/dashpot acts on the
    drift y - x - h th; the soil elements act on x and th."""
    a = np.array([1.0, -1.0, -h])
    M = np.diag([m, mf, Jf])
    K = k * np.outer(a, a) + np.diag([0.0, ks, kth])
    C = c * np.outer(a, a) + np.diag([0.0, cs, cth])
    return M, C, K


def complex_modes(M, C, K):
    """Lowest-frequency damped mode of M q'' + C q' + K q = 0:
    returns (frequency Hz, damping ratio)."""
    n = M.shape[0]
    Mi = np.linalg.inv(M)
    A = np.zeros((2 * n, 2 * n))
    A[:n, n:] = np.eye(n)
    A[n:, :n] = -Mi @ K
    A[n:, n:] = -Mi @ C
    ev = np.linalg.eigvals(A)
    ev = ev[ev.imag > 1e-9]
    lam = ev[np.argmin(np.abs(ev))]
    wn = abs(lam)
    return wn / (2.0 * math.pi), -lam.real / wn


def energy_weighted_zeta(M, C, K, k, c, ks, cs, kth, cth, h):
    """Composite damping from the undamped mode: zeta = w sum(c_j d_j^2) /
    (2 sum(k_j d_j^2)), d_j the deformation of element j in the mode."""
    w2, ph = eigh(K, M)
    w = math.sqrt(w2[0])
    v = ph[:, 0]
    d = [v[0] - v[1] - h * v[2], v[1], v[2]]
    num = c * d[0] ** 2 + cs * d[1] ** 2 + cth * d[2] ** 2
    den = k * d[0] ** 2 + ks * d[1] ** 2 + kth * d[2] ** 2
    return w * num / (2.0 * den), w / (2.0 * math.pi)


# ------------------------------------------------------------ anchorage
def anchor_loads(W_kN, a_h_g, a_v_g, h_cg, width, depth, ax, ay, n_x=2, n_y=2):
    """Rigid base plate, horizontal acceleration along the width direction,
    upward vertical acceleration reduces the weight. Rotation about the
    compression edge; the whole tension is carried by the anchor row farthest
    from that edge. Returns dict with total tension, tension per anchor, shear
    per anchor, restoring moment, overturning moment, sliding force."""
    Wv = W_kN * (1.0 - a_v_g)
    F = W_kN * a_h_g
    Mot = F * h_cg
    Mres = Wv * width / 2.0
    lever = (width + ax) / 2.0  # distance from compression edge to the far anchor row
    T_tot = max(0.0, (Mot - Mres) / lever)
    n_far = n_y
    T = T_tot / n_far
    V = F / (n_x * n_y)
    return dict(F=F, Wv=Wv, Mot=Mot, Mres=Mres, lever=lever, T_tot=T_tot, T=T, V=V,
                uplift=T_tot > 0.0)


def interaction_linear(T, Tn, V, Vn):
    return T / Tn + V / Vn


def interaction_ellipse(T, Tn, V, Vn):
    return (T / Tn) ** 2 + (V / Vn) ** 2


# ------------------------------------------------------------ reliability (loads)
def design_point(mu, sd, muR, sdR, beta):
    """FORM for g = R - sum(S_i), independent normals. Returns beta_actual-free
    design values S_i* and R*, and the direction cosines alpha."""
    mu = np.asarray(mu, float)
    sd = np.asarray(sd, float)
    sdS = math.sqrt(np.sum(sd ** 2))
    sg = math.sqrt(sdR ** 2 + sdS ** 2)
    aR = sdR / sg
    aS = sd / sg
    Sstar = mu + aS * beta * sd
    Rstar = muR - aR * beta * sdR
    return Sstar, Rstar, aS, aR


def resistance_for_beta(mu, sd, beta, cov_R):
    """Mean resistance muR such that (muR - muS) / sqrt(sdR^2 + sdS^2) = beta
    with sdR = cov_R * muR (quadratic solved in closed form)."""
    muS = float(np.sum(mu))
    vS = float(np.sum(np.asarray(sd) ** 2))
    # (muR - muS)^2 = beta^2 (cov^2 muR^2 + vS)
    a = 1.0 - (beta * cov_R) ** 2
    b = -2.0 * muS
    c = muS ** 2 - beta ** 2 * vS
    disc = b * b - 4 * a * c
    return (-b + math.sqrt(disc)) / (2 * a)


# ------------------------------------------------------------ qualification
def half_power_zeta(f, H):
    """Damping ratio from a sampled magnitude curve by the half-power points
    with linear interpolation of the crossings at peak / sqrt(2)."""
    H = np.asarray(H, float)
    i = int(np.argmax(H))
    hp = H[i] / math.sqrt(2.0)
    j = i
    while j > 0 and H[j] > hp:
        j -= 1
    f1 = f[j] + (hp - H[j]) * (f[j + 1] - f[j]) / (H[j + 1] - H[j])
    k = i
    while k < len(H) - 1 and H[k] > hp:
        k += 1
    f2 = f[k - 1] + (H[k - 1] - hp) * (f[k] - f[k - 1]) / (H[k - 1] - H[k])
    return (f2 - f1) / (f[i] + 0.0) / 2.0, f[i]
