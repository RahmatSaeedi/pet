"""Chapter 44 model: pure functions for human factors, flows and envelope arithmetic.

Everything here is plain mathematics on teaching inputs (register group hf,
tag c, A-860 ... A-876). Nothing is a limit, a set point or a procedure.
"""
from __future__ import annotations

import itertools
import math
import random
from statistics import NormalDist

ND = NormalDist()


def Phi(z: float) -> float:
    return 0.5 * (1.0 + math.erf(z / math.sqrt(2.0)))


# ------------------------------------------------------------ HFE process
def stage_escape(detect, growth, base, escape):
    """Expected relative cost per latent problem when stage i finds it with
    probability detect[i] and fixing at stage i costs base*growth**i; a problem
    that survives every stage costs `escape`. Returns (cost, survive, found_at)."""
    s = 1.0
    cost = 0.0
    found = []
    for i, p in enumerate(detect):
        f = s * p
        found.append(f)
        cost += f * base * growth ** i
        s *= (1.0 - p)
    cost += s * escape
    return cost, s, found


# ------------------------------------------------------------ V&V sampling
def p_found(p: float, k: int) -> float:
    return 1.0 - (1.0 - p) ** k


def k_needed(p: float, conf: float) -> int:
    return math.ceil(math.log(1.0 - conf) / math.log(1.0 - p))


def chapman(n1, n2, m):
    n = (n1 + 1) * (n2 + 1) / (m + 1) - 1
    var = (n1 + 1) * (n2 + 1) * (n1 - m) * (n2 - m) / ((m + 1) ** 2 * (m + 2))
    return n, var


def chapman_sim(N, p, trials, seed, hetero=None):
    """Two independent evaluators each find problem j with probability p_j.
    hetero: list of per-problem probabilities (length N) or None (all p)."""
    rng = random.Random(seed)
    ps = hetero if hetero is not None else [p] * N
    ests = []
    for _ in range(trials):
        a = [rng.random() < q for q in ps]
        b = [rng.random() < q for q in ps]
        n1, n2 = sum(a), sum(b)
        m = sum(1 for x, y in zip(a, b) if x and y)
        ests.append((n1 + 1) * (n2 + 1) / (m + 1) - 1)
    mean = sum(ests) / trials
    sd = math.sqrt(sum((e - mean) ** 2 for e in ests) / (trials - 1))
    return mean, sd, sd / math.sqrt(trials)


# ------------------------------------------------------------ task times
def fitts(D, W, a, b):
    return a + b * math.log2(D / W + 1.0)


def hick(n, b):
    return b * math.log2(n + 1.0)


# ------------------------------------------------------------ link analysis
def link_weights(freq, imp):
    n = len(freq)
    return [[freq[i][j] * imp[i][j] for j in range(n)] for i in range(n)]


def layout_cost(w, xs, ys, perm):
    """perm[i] = slot of element i. Cost = sum over pairs i<j of w_ij * d(slot_i, slot_j)."""
    n = len(w)
    c = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            si, sj = perm[i], perm[j]
            c += w[i][j] * math.hypot(xs[si] - xs[sj], ys[si] - ys[sj])
    return c


def all_costs(w, xs, ys, fixed=None):
    n = len(w)
    res = []
    for perm in itertools.permutations(range(n)):
        if fixed and any(perm[e] != s for e, s in fixed.items()):
            continue
        res.append((layout_cost(w, xs, ys, perm), perm))
    return res


def mean_pair_distance(xs, ys):
    n = len(xs)
    s = 0.0
    k = 0
    for a in range(n):
        for b in range(a + 1, n):
            s += math.hypot(xs[a] - xs[b], ys[a] - ys[b])
            k += 1
    return s / k


def swap_descent(w, xs, ys, perm):
    perm = list(perm)
    best = layout_cost(w, xs, ys, perm)
    improved = True
    steps = 0
    while improved:
        improved = False
        for i in range(len(perm)):
            for j in range(i + 1, len(perm)):
                q = perm[:]
                q[i], q[j] = q[j], q[i]
                c = layout_cost(w, xs, ys, q)
                if c < best - 1e-12:
                    perm, best, improved = q, c, True
                    steps += 1
    return perm, best, steps


def spearman(a, b):
    def ranks(v):
        order = sorted(range(len(v)), key=lambda i: v[i])
        r = [0.0] * len(v)
        for k, i in enumerate(order):
            r[i] = k + 1.0
        return r
    ra, rb = ranks(a), ranks(b)
    n = len(a)
    d2 = sum((x - y) ** 2 for x, y in zip(ra, rb))
    return 1.0 - 6.0 * d2 / (n * (n * n - 1))


# ------------------------------------------------------------ anthropometry
def mix_cdf(x, mf, sf, mm, sm, share_f):
    return share_f * Phi((x - mf) / sf) + (1 - share_f) * Phi((x - mm) / sm)


def mix_ppf(p, mf, sf, mm, sm, share_f):
    lo, hi = mf - 6 * sf, mm + 6 * sm
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if mix_cdf(mid, mf, sf, mm, sm, share_f) < p:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def biv_box(rho, a, b, n=4001, lim=8.0):
    """P(a<=X<=b and a<=Y<=b) for standard bivariate normal with correlation rho,
    by trapezoid integration of phi(x)[Phi((b-rho x)/s)-Phi((a-rho x)/s)]."""
    s = math.sqrt(1.0 - rho * rho)
    h = (b - a) / (n - 1)
    tot = 0.0
    for k in range(n):
        x = a + k * h
        dens = math.exp(-0.5 * x * x) / math.sqrt(2 * math.pi)
        val = dens * (Phi((b - rho * x) / s) - Phi((a - rho * x) / s))
        tot += val * (0.5 if k in (0, n - 1) else 1.0)
    return tot * h


def biv_opposite(rho, z, n=8001, lim=8.0):
    """P(X <= z and Y >= -z): a 'bigger is worse' constraint on X together with a
    'smaller is worse' constraint on Y (the opposite-direction pair), by trapezoid
    integration of phi(x)[1 - Phi((-z - rho x)/s)] over x from -lim to z."""
    s = math.sqrt(1.0 - rho * rho)
    h = (z + lim) / (n - 1)
    tot = 0.0
    for k in range(n):
        x = -lim + k * h
        dens = math.exp(-0.5 * x * x) / math.sqrt(2 * math.pi)
        val = dens * (1.0 - Phi((-z - rho * x) / s))
        tot += val * (0.5 if k in (0, n - 1) else 1.0)
    return tot * h


def biv_box_mc(rho, a, b, n, seed):
    rng = random.Random(seed)
    s = math.sqrt(1.0 - rho * rho)
    hit = 0
    for _ in range(n):
        x = rng.gauss(0, 1)
        y = rho * x + s * rng.gauss(0, 1)
        if a <= x <= b and a <= y <= b:
            hit += 1
    p = hit / n
    return p, math.sqrt(p * (1 - p) / n)


# ------------------------------------------------------------ reach and sight
def reach_ok(H, x, z, r_ratio, sh_ratio):
    """Idealised: standing, shoulder at sh_ratio*H, grip reach r_ratio*H, point
    at horizontal distance x and height z."""
    return math.hypot(x, z - sh_ratio * H) <= r_ratio * H


def reach_interval(x, z, r_ratio, sh_ratio):
    """Statures H for which the point is reachable: roots of
    (r H)^2 - x^2 - (z - s H)^2 >= 0, i.e. (r^2 - s^2) H^2 + 2 s z H - x^2 - z^2 >= 0."""
    A = r_ratio ** 2 - sh_ratio ** 2
    B = 2 * sh_ratio * z
    C = -(x * x + z * z)
    disc = B * B - 4 * A * C
    if disc < 0:
        return None
    sq = math.sqrt(disc)
    r1, r2 = (-B - sq) / (2 * A), (-B + sq) / (2 * A)
    return min(r1, r2), max(r1, r2), A


def visual_angle_arcmin(h, d):
    return math.degrees(2 * math.atan(h / (2 * d))) * 60.0


def char_height(theta_arcmin, d):
    return 2 * d * math.tan(math.radians(theta_arcmin / 60.0) / 2)


def window_fov_deg(w, a, t):
    return 2 * math.degrees(math.atan(w / (2 * (a + t))))


def min_visible_height(e, c_h, c_d, D):
    """Eye at height e looks over a console edge of height c_h located c_d in
    front of the eye (horizontal), toward a vertical display plane at horizontal
    distance D: lowest visible height on that plane (by similar triangles)."""
    if e <= c_h:
        return float("inf")
    return e - (e - c_h) * D / c_d


def window_fov_refracted_deg(w, a, t, n):
    """Full field of view through one slab of index n: the outermost ray leaves
    the eye at theta, runs at theta' in the glass (Snell) and just meets the far
    edge: a tan(theta) + t tan(theta') = w/2."""
    lo, hi = 0.0, math.radians(89.9)
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        tp = math.asin(math.sin(mid) / n)
        if a * math.tan(mid) + t * math.tan(tp) < w / 2:
            lo = mid
        else:
            hi = mid
    return 2 * math.degrees(0.5 * (lo + hi))


# ------------------------------------------------------------ alarms
def poisson_tail(lam, k):
    """P(N >= k) for N ~ Poisson(lam)."""
    s = 0.0
    term = math.exp(-lam)
    for i in range(k):
        s += term
        term *= lam / (i + 1)
    return max(0.0, 1.0 - s)


def mm1(lam_h, service_s):
    mu = 3600.0 / service_s
    rho = lam_h / mu
    return rho, mu


def mm1_wq_s(lam_h, service_s):
    rho, mu = mm1(lam_h, service_s)
    if rho >= 1:
        return float("inf")
    return rho * service_s / (1 - rho)


def md1_wq_s(lam_h, service_s):
    """Mean wait with a FIXED service time (Poisson arrivals): half of M/M/1."""
    return mm1_wq_s(lam_h, service_s) / 2


def p_late_with_wait(T_min, med_min, sigma, lam_h, service_s, n=200000, upper=60.0):
    """P(wait + response > T): wait of the M/M/1 queue (atom 1-rho at zero, then
    exponential) added to a lognormal response. Trapezoid over the wait."""
    rho, mu = mm1(lam_h, service_s)
    k = (1 - rho) * 60.0 / service_s          # per minute
    late = lambda w: 1.0 if w >= T_min else p_late(T_min - w, med_min, sigma)
    top = min(upper, 40.0 / k)
    h = top / n
    tot = sum((0.5 if i in (0, n) else 1.0) * rho * k * math.exp(-k * i * h) * late(i * h) for i in range(n + 1)) * h
    return (1 - rho) * late(0.0) + tot


def mm1_sim(lam_h, service_s, n, seed):
    """Discrete-event M/M/1 (Lindley recursion): mean wait in queue (s)."""
    rng = random.Random(seed)
    lam = lam_h / 3600.0
    mu = 1.0 / service_s
    w = 0.0
    tot = 0.0
    tot2 = 0.0
    warm = n // 10
    cnt = 0
    for i in range(n):
        s = rng.expovariate(mu)
        a = rng.expovariate(lam)
        w = max(0.0, w + s - a)
        if i >= warm:
            tot += w
            tot2 += w * w
            cnt += 1
    mean = tot / cnt
    return mean


def branching_total(m):
    return 1.0 / (1.0 - m) if m < 1 else float("inf")


def p_late(T, med, sigma):
    return 1.0 - Phi(math.log(T / med) / sigma)


# ------------------------------------------------------------ wayfinding
def decision_error(k, c_bit, signed=False, sign_factor=1.0):
    if k <= 1:
        return 0.0
    p = c_bit * math.log2(k)
    return p * (sign_factor if signed else 1.0)


def route_stats(length_m, nodes, c_bit, sign_factor, v, detour_s):
    """nodes: list of (k_choices, signed). Returns success, expected time (s)."""
    ps = [decision_error(k, c_bit, s, sign_factor) for k, s in nodes]
    succ = 1.0
    for p in ps:
        succ *= (1 - p)
    t = length_m / v + sum(ps) * detour_s
    return succ, t, sum(ps)


# ------------------------------------------------------------ accessibility
def ramp_force(mass, mu_r, ratio):
    th = math.atan(1.0 / ratio)
    return mass * 9.81 * (math.sin(th) + mu_r * math.cos(th)), th


def ramp_ratio_for_force(mass, mu_r, F):
    """Largest slope tan(theta) the force F can sustain, small-angle exact form
    solved by bisection on F = m g (sin + mu cos)."""
    lo, hi = 0.0, math.radians(30)
    for _ in range(100):
        mid = 0.5 * (lo + hi)
        f = mass * 9.81 * (math.sin(mid) + mu_r * math.cos(mid))
        if f < F:
            lo = mid
        else:
            hi = mid
    return 1.0 / math.tan(0.5 * (lo + hi))


# ------------------------------------------------------------ decontamination
def pen_fraction(s_um, film_um):
    return s_um / (s_um + film_um)


def decon_residual(phi, r, rp, n):
    return (1 - phi) * (1 - r) ** n + phi * (1 - rp) ** n


def cycles_to(target, phi, r, rp, nmax=500):
    for n in range(nmax + 1):
        if decon_residual(phi, r, rp, n) <= target:
            return n
    return None


def mixture_wait_h(target, half_lives, shares):
    """Hours until the SUM of the parts, each with its own half-life and starting
    share (shares relative to the first part), is `target` of the starting sum."""
    tot0 = sum(shares)
    lo, hi = 0.0, 1e5
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if sum(s * 2 ** (-mid / T) for s, T in zip(shares, half_lives)) / tot0 > target:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)


def wait_time_h(df, half_life_h):
    return half_life_h * math.log2(df)


# ------------------------------------------------------------ selection matrix
def weighted(scores, weights):
    return [sum(s * w for s, w in zip(row, weights)) for row in scores]


def minmax_norm(scores):
    cols = list(zip(*scores))
    out = []
    for row in scores:
        out.append([(v - min(c)) / (max(c) - min(c)) for v, c in zip(row, cols)])
    return out


def dirichlet(rng, alpha):
    g = [rng.gammavariate(a, 1.0) for a in alpha]
    s = sum(g)
    return [x / s for x in g]


# ------------------------------------------------------------ corridor corner
def corner_lmax(a, b, w, n=20001):
    """Longest rectangle (width w) passing a right-angle corner between
    corridors of widths a and b: min over theta of
    (a cos t + b sin t - w)/(sin t cos t)."""
    best = float("inf")
    arg = None
    for k in range(1, n):
        t = (math.pi / 2) * k / n
        v = (a * math.cos(t) + b * math.sin(t) - w) / (math.sin(t) * math.cos(t))
        if v < best:
            best, arg = v, t
    return best, arg


def ladder_closed(a, b):
    return (a ** (2 / 3) + b ** (2 / 3)) ** 1.5


def rect_fits_at_angle(L, w, a, b, t, step=0.01):
    """Brute force: does a rectangle L x w at angle t fit the L-shaped corridor?
    Outer walls x=0 and y=0; corridor 1 occupies y in [0,a], x>=0; corridor 2
    occupies x in [0,b], y>=0; inner corner (b,a). Search the centre."""
    c, s = math.cos(t), math.sin(t)
    # long axis direction (c,-s) from the y-wall toward the x-wall: ladder along x/X+y/Y=1
    ux, uy = c, -s
    vx, vy = s, c  # unit normal toward the inner corner
    corners_local = [(-L / 2, -w / 2), (L / 2, -w / 2), (L / 2, w / 2), (-L / 2, w / 2)]

    def inside(px, py):
        if px < 0 or py < 0:
            return False
        return (py <= a) or (px <= b)

    def poly_contains_corner(cx, cy):
        # inner corner must not be strictly inside the rectangle
        dx, dy = b - cx, a - cy
        lu = dx * ux + dy * uy
        lv = dx * vx + dy * vy
        return abs(lu) < L / 2 and abs(lv) < w / 2

    x_max = L * c / 2 + w + b + a
    y_max = L * s / 2 + w + b + a
    nx = int(x_max / step)
    ny = int(y_max / step)
    for ix in range(nx + 1):
        cx = ix * step
        for iy in range(ny + 1):
            cy = iy * step
            ok = True
            for (lx, ly) in corners_local:
                px = cx + lx * ux + ly * vx
                py = cy + lx * uy + ly * vy
                if not inside(px, py):
                    ok = False
                    break
            if ok and not poly_contains_corner(cx, cy):
                # also check edge midpoints against the inner corner region
                mid_ok = True
                for k in range(1, 24):
                    f = k / 24.0
                    for (ax, ay, bx, by) in ((-L / 2, -w / 2, L / 2, -w / 2), (-L / 2, w / 2, L / 2, w / 2),
                                             (-L / 2, -w / 2, -L / 2, w / 2), (L / 2, -w / 2, L / 2, w / 2)):
                        lx = ax + f * (bx - ax)
                        ly = ay + f * (by - ay)
                        px = cx + lx * ux + ly * vx
                        py = cy + lx * uy + ly * vy
                        if not inside(px, py):
                            mid_ok = False
                if mid_ok:
                    return True
    return False


# ------------------------------------------------------------ lifting
def sling_tension(W, angle_deg, legs=2):
    return W / (legs * math.sin(math.radians(angle_deg)))


def sling_length(half_spacing, angle_deg):
    return half_spacing / math.cos(math.radians(angle_deg))


def pendulum_period(L):
    return 2 * math.pi * math.sqrt(L / 9.81)


# ------------------------------------------------------------ route dose
def pass_dose_uGy(gamma, A_MBq, b_m, v_m_s, x1=None, x2=None):
    """Air kerma along a straight path past a point source at offset b.
    Infinite path: gamma*A*pi/(b*v). Finite: arctan form. gamma in uGy m2/(MBq h);
    v in m/s converted to m/h."""
    v_h = v_m_s * 3600.0
    if x1 is None:
        return gamma * A_MBq * math.pi / (b_m * v_h)
    return gamma * A_MBq / (b_m * v_h) * (math.atan(x2 / b_m) - math.atan(x1 / b_m))


def pass_dose_numeric(gamma, A_MBq, b_m, v_m_s, half_len=200.0, n=400000):
    v_h = v_m_s * 3600.0
    h = 2 * half_len / n
    tot = 0.0
    for k in range(n + 1):
        x = -half_len + k * h
        f = 1.0 / (x * x + b_m * b_m)
        tot += f * (0.5 if k in (0, n) else 1.0)
    return gamma * A_MBq * tot * h / v_h


def frac_within(x_over_b):
    return 2.0 / math.pi * math.atan(x_over_b)


# ------------------------------------------------------------ envelope
def u_value(layers_mm, lam, rsi, rse):
    R = rsi + rse + sum(d / 1000.0 / l for d, l in zip(layers_mm, lam))
    return 1.0 / R, R


def t_surface(U, rsi, ti, te):
    return ti - U * rsi * (ti - te)


def infiltration_W(ach, V, dT):
    return 0.335 * ach * V * dT


# ------------------------------------------------------------ durability
def carb_time_years(c_mm, K):
    return (c_mm / K) ** 2


def init_prob_exact(t, c_med, c_cov, k_med, k_gsd):
    """P(t_init <= t) for ln t_init = 2 ln c - 2 ln K, both lognormal."""
    sc = math.sqrt(math.log(1 + c_cov ** 2))
    sk = math.log(k_gsd)
    mu = 2 * math.log(c_med) - 2 * math.log(k_med)
    sig = 2 * math.sqrt(sc ** 2 + sk ** 2)
    return Phi((math.log(t) - mu) / sig), mu, sig


def init_prob_mc(t, c_med, c_cov, k_med, k_gsd, n, seed):
    rng = random.Random(seed)
    sc = math.sqrt(math.log(1 + c_cov ** 2))
    sk = math.log(k_gsd)
    hit = 0
    for _ in range(n):
        c = c_med * math.exp(sc * rng.gauss(0, 1))
        K = k_med * math.exp(sk * rng.gauss(0, 1))
        if (c / K) ** 2 <= t:
            hit += 1
    p = hit / n
    return p, math.sqrt(p * (1 - p) / n)


def weakest_link(p, N):
    return 1.0 - (1.0 - p) ** N
