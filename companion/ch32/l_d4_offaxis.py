"""Lesson d4: tightening the Ar-41 tube bound. The disc model of lesson d2
puts the AXIS flux on the whole cross-section; here the flux is integrated
over the cross-section (same isotropic one-sided inlet, no walls).

Three routes, so that no number stands on one of them (D-938, extended to
deterministic quadrature): (1) a Gauss grid over the inlet disc, which is
SHOWN to fail near the inlet; (2) the exact reduction to one integral over the
distance between two points of the disc; (3) a ray-tracing Monte Carlo of the
reciprocal problem, with its standard error and history count."""
import math
import numpy as np
from scipy.integrate import quad
import common as c
import model as m
from homayoun import data

r = c.Report()
nn = data.nuclear()
n40 = m.ar40_density(nn["air32"]["density_g_cm3"], nn["air32"]["mass_fraction"]["Ar"],
                     nn["ar40"]["abundance_Ar40"]["value"], nn["atomic_weight"]["Ar"]["value"])
sig = nn["ar40"]["sigma_th_b"]["value"] * 1e-24
beam = data.reg("ch31.beam")
L = float(beam["tube_length_cm"])
a = float(beam["aperture_cm"][int(c.reg("ar41_tube")["aperture_index"])]) / 2
phi = c.ho(26, "position.reflector_pitch_4.phi2")
# [start: omega]


def make_grid(N):
    """Gauss-Legendre grid over the inlet disc (N nodes in s and in psi):
    returns mean(z), the flux over the cross-section at depth z / phi_in."""
    xg, wg = np.polynomial.legendre.leggauss(N)
    psi, wpsi = (xg + 1) * math.pi, wg * math.pi        # 0..2pi
    sg, wsg = (xg + 1) * 0.5 * a, wg * 0.5 * a          # 0..a
    S, P = np.meshgrid(sg, psi, indexing="ij")
    W = wsg[:, None] * wpsi[None, :]

    def omega(rho, z):
        """Solid angle of the inlet disc seen from (rho, z): the integral
        of z dA / d^3 with d^2 = z^2 + rho^2 + s^2 - 2 rho s cos(psi)."""
        d2 = z * z + rho * rho + S * S - 2 * rho * S * np.cos(P)
        return float((z * S / d2 ** 1.5 * W).sum())

    def mean(z):
        tot = sum(w * rr * omega(rr, z) for rr, w in zip(sg, wsg))
        return tot * 2 * math.pi / (math.pi * a * a) / (4 * math.pi)
    return mean
# [end: omega]
# [start: exact]


def pdf_distance(s):
    """Density of the distance s between two uniform random points of a disc
    of radius a (0 <= s <= 2a)."""
    x = s / (2 * a)
    return (4 * s / (math.pi * a * a)
            * (math.acos(x) - x * math.sqrt(1 - x * x)))


def mean_exact(z):
    """Cross-section mean flux / phi_in at depth z:
    (a^2/4) E[z/(z^2+s^2)^1.5]."""
    pts = [q for q in (z, 10 * z, 100 * z) if q < 2 * a]
    v = quad(lambda s: pdf_distance(s) * z / (z * z + s * s) ** 1.5, 0, 2 * a,
             points=pts, limit=400, epsabs=0, epsrel=1e-12)[0]
    return a * a / 4 * v


def tube_integral_exact():
    """Integral over z of the mean flux / phi_in. The z integral is done
    by hand first: int z/(z^2+s^2)^1.5 dz = 1/s - 1/sqrt(L^2+s^2)."""
    v, err = quad(
        lambda s: pdf_distance(s) * (1 / s - 1 / math.sqrt(L * L + s * s)),
        0, 2 * a, epsabs=0, epsrel=1e-13)
    return a * a / 4 * v, err
# [end: exact]


def axis(z):
    return 0.5 * (1.0 - z / math.sqrt(z * z + a * a))


disc_int = 0.5 * (a + L - math.sqrt(L * L + a * a))          # integral of axis(z) dz
r.kv("tube radius a", a, ".1f", "cm")
r.kv("tube length L", L, ".0f", "cm")
r.kv("normalisation of the distance density", quad(pdf_distance, 0, 2 * a)[0], ".6f")
r.line()
g120 = make_grid(120)
rows = []
for z in (0.001, 0.01, 0.03, 0.1, 1.0, 3.0, 10.0, 30.0, 100.0):
    me = mean_exact(z)
    rows.append([z, axis(z), me, me / axis(z), g120(z) / me, a / 120 / z])
r.table(["z cm", "axis/phi_in", "mean exact", "mean/axis", "grid/exact", "dx/z"],
        rows, [".3f", ".4e", ".4e", ".4f", ".4f", ".2f"])
r.line("grid = 120-node Gauss grid; dx = a/120 = 0.025 cm; the integrand has width z")
r.line("physical ceiling of the flux for a one-sided isotropic inlet: 0.5 phi_in")
r.kv("grid value at z = 0.001 cm (ceiling 0.5)", g120(0.001), ".4f")
r.line()
# the grid route integrated over z (12 panels, 6 Gauss nodes each), three grids
edges = [0, 0.01, 0.03, 0.1, 0.3, 1, 3, 10, 30, 100, 300, L]
xz, wz = np.polynomial.legendre.leggauss(6)
exact_int, exact_err = tube_integral_exact()
R_exact = exact_int / disc_int
rows = []
prev = None
for N in (24, 48, 120):
    g = make_grid(N)
    tot = 0.0
    for lo, hi in zip(edges[:-1], edges[1:]):
        for x, w in zip(xz, wz):
            z = 0.5 * (hi - lo) * x + 0.5 * (hi + lo)
            tot += 0.5 * (hi - lo) * w * g(z)
    Rn = tot / disc_int
    rows.append([N, a / N, Rn, "" if prev is None else f"{Rn / prev - 1:+.2%}", f"{Rn / R_exact - 1:+.2%}"])
    prev = Rn
r.table(["nodes", "dx cm", "ratio", "step change", "true error"], rows,
        ["", ".4f", ".5f", "", ""])
r.line("step change = what a node-to-node comparison would report;")
r.line("true error = against the exact route below (same side, so the step hides it)")
r.line()
# the exact route and its two checks
r.kv("exact route: integrated / disc, quadrature", R_exact, ".7f")
r.kv("  quadrature error estimate", exact_err * a * a / 4 / disc_int, ".1e")
R_closed = (16 * a / (3 * math.pi) - a * a / L) / (2 * (a + L - math.sqrt(L * L + a * a)))
r.kv("closed form, mean chord, L >> a", R_closed, ".7f")
r.kv("  closed form / quadrature - 1", R_closed / R_exact - 1, ".1e")
r.kv("limit L -> infinity: 8/(3 pi)", 8 / (3 * math.pi), ".7f")
# Monte Carlo of the reciprocal problem: mean track length of a cosine-weighted
# ray entering at a uniform point of the disc, with seed and standard error
rng = np.random.default_rng(20261203)
n_hist, chunk = 4_000_000, 1_000_000
s1 = s2 = 0.0
for _ in range(n_hist // chunk):
    rho = a * np.sqrt(rng.random(chunk))
    ph = 2 * math.pi * rng.random(chunk)
    x0, y0 = rho * np.cos(ph), rho * np.sin(ph)
    mu = np.sqrt(rng.random(chunk))
    st = np.sqrt(1 - mu * mu)
    az = 2 * math.pi * rng.random(chunk)
    b = x0 * np.cos(az) + y0 * np.sin(az)
    tau = -b + np.sqrt(b * b + a * a - (x0 * x0 + y0 * y0))     # transverse path to the wall
    ell = np.minimum(tau / np.maximum(st, 1e-12), L / mu)
    s1 += ell.sum()
    s2 += (ell * ell).sum()
mean_l = s1 / n_hist
se_l = math.sqrt((s2 / n_hist - mean_l ** 2) / n_hist)
den = 2 * (a + L - math.sqrt(L * L + a * a))
r.kv("Monte Carlo ratio (ray tracing)", mean_l / den, ".5f")
r.kv("  standard error", se_l / den, ".5f")
r.kv("  histories", n_hist, ",d")
r.kv("  (MC - exact) / standard error", (mean_l / den - R_exact) / (se_l / den), ".2f")
r.line()
P_exact = n40 * sig * math.pi * a * a * phi * exact_int
P_disc = m.tube_production(n40, sig, phi, a, L)
P_bound = m.saturation_rate(n40, sig, phi, math.pi * a * a * L)
r.kv("Ar-41 per s, disc (axis) model", P_disc, ".4e", "1/s")
r.kv("Ar-41 per s, cross-section integrated", P_exact, ".4e", "1/s")
r.kv("integrated / axis model", P_exact / P_disc, ".4f")
r.kv("axis model above integrated (integrated base)", P_disc / P_exact - 1, "+.4f")
r.kv("integrated below axis model (axis-model base)", P_exact / P_disc - 1, "+.4f")
r.kv("bound / integrated", P_bound / P_exact, ".1f")
r.kv("bound / axis model (lesson d2)", P_bound / P_disc, ".1f")
r.line("same isotropic one-sided inlet, no walls, no scattering in the tube")
r.save(c.out("l_d4_offaxis"))
