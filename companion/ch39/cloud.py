"""Photon kerma at the ground from the whole plume, not only from the air at
the receptor (lesson i2).  Point kernel in air,
    K = int C(r) E (mu_en/rho) B(mu r) exp(-mu r) / (4 pi r^2) dV,
in spherical coordinates about the receptor, where dV/r^2 = dr dOmega and the
1/r^2 cancels.  B is the infinite-water buildup of Chapter 33 (geometric-
progression fit): water and air both scatter by the Compton effect here.
`factors` gives K divided by the half-space kerma of the ground concentration.
The ground scatters nothing back in this model."""
from __future__ import annotations

import functools
import math

import numpy as np

import common as c
from common import m

ENERGIES = (0.5, 1.0, 2.0)


@functools.lru_cache(maxsize=None)
def buildup_fit():
    m33, c33 = c.load(33, "model"), c.load(33, "common")
    X = np.array([0.5, 1, 2, 3, 4, 5, 7, 10])
    return {E: m33.gp_fit(X, c33.b_at(c33.load_case("water", E), X))[0] for E in ENERGIES}


def B(E, x):
    return c.load(33, "model").gp_buildup(x, *buildup_fit()[E])


def _gl(a, b, n):
    t, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (b - a) * t + 0.5 * (a + b), 0.5 * (b - a) * w


def plume_kernel(conc, E, n=1, uncollided=False):
    """int C E mu_en/rho B e^(-mu r)/(4 pi r^2) dV in Gy per unit of C's time
    integral; conc(dx, y, z) with dx downwind of the receptor."""
    mu, men = c.mu_air(E), c.mu_en_rho_air(E)
    pieces = [(0, 5), (5, 20), (20, 60), (60, 150), (150, 300), (300, 600), (600, 1500), (1500, 4000)]
    r, wr = map(np.concatenate, zip(*[_gl(a, b, 14 * n) for a, b in pieces]))
    s, ws = _gl(0.0, 1.0, 40 * n)                 # azimuth, dense near the wind axis
    ph, wp = 0.5 * math.pi * s ** 3, 0.5 * math.pi * 3 * s ** 2 * ws
    q, wq = _gl(0.0, 1.0, 50 * n)                 # elevation, dense near the horizon
    el, we = 0.5 * math.pi * q ** 2, 0.5 * math.pi * 2 * q * wq
    P, L = np.meshgrid(ph, el, indexing="ij")
    W = np.outer(wp, we * np.cos(el)) * 2.0       # both sides of the axis
    tot = 0.0
    for sign in (1.0, -1.0):
        for rr, w in zip(r, wr):
            C = conc(sign * rr * np.cos(L) * np.cos(P), rr * np.cos(L) * np.sin(P), rr * np.sin(L))
            b = 1.0 if uncollided else float(B(E, mu * rr))
            tot += w * b * math.exp(-mu * rr) * float((W * C).sum())
    return tot * E * m.MEV * men / (4.0 * math.pi)


def half_space(E):
    """Uniform cloud in the upper half space: E/(2 rho) by energy balance."""
    return 0.5 * E * m.MEV / c.air_density_kg_m3()


def path_conc(cls, x0, path, H=None, u=None):
    """Concentration per unit release rate around a receptor at x0."""
    import chain as ch
    g = c.reg("stack.geometry")
    if u is None or H is None:
        _, uu, HH = ch.chi_q_at(cls, x0, path)
        u, H = uu if u is None else u, HH if H is None else H
    add = 0.0 if path == "vented" else g["wake_c"] * g["building_height_m"] * g["building_width_m"] / math.pi

    def conc(dx, y, z):
        x = x0 + dx
        on = x > 1.0
        sy, sz = ch.sigmas(cls, np.where(on, x, 1.0))
        sy, sz = np.sqrt(sy ** 2 + add), np.sqrt(sz ** 2 + add)
        return np.where(on, m.plume(1.0, u, y, z, H, sy, sz), 0.0)
    return conc, u, H


@functools.lru_cache(maxsize=None)
def kerma_per_release(cls, x0, path, E, H=None, u=None, n=1, uncollided=False):
    """Gy per Bq released, whole plume, photon of energy E each decay."""
    conc, _, _ = path_conc(cls, x0, path, H, u)
    return plume_kernel(conc, E, n, uncollided)


@functools.lru_cache(maxsize=None)
def factors(cls, x0, path):
    """{E: whole-plume kerma / half-space kerma of the ground concentration}."""
    import chain as ch
    cq = ch.chi_q_at(cls, x0, path)[0]
    return {E: kerma_per_release(cls, x0, path, E) / (cq * half_space(E)) for E in ENERGIES}


def at_energy(f, e):
    """Log interpolation in energy; energies outside 0.5 to 2 MeV take the end."""
    le = [math.log(E) for E in ENERGIES]
    return math.exp(np.interp(math.log(max(e, 1e-3)), le, [math.log(f[E]) for E in ENERGIES]))


def main():
    import chain as ch
    r = c.Report()
    r.line("Energy balance of the buildup: int B e^-x dx must equal mu/mu_en")
    t = np.linspace(0, 40, 80001)
    rows = []
    for E in ENERGIES:
        I = float(np.trapezoid(B(E, t) * np.exp(-t), t))
        need = c.mu_air(E) / (c.mu_en_rho_air(E) * c.air_density_kg_m3())
        rows.append([E, 1 / c.mu_air(E), I, need, I / need - 1])
    r.table(["E MeV", "mfp m", "integral", "mu/mu_en", "diff"], rows, ["g", ".1f", ".4f", ".4f", "+.3f"])
    r.line()
    uni = plume_kernel(lambda a, b, z: np.ones_like(z), 1.0)
    r.kv("uniform half space by the kernel / energy balance - 1", uni / half_space(1.0) - 1, "+.4f")
    a, b = (kerma_per_release("D", 500.0, "vented", 1.0, n=k) for k in (1, 2))
    r.kv("grid check, stack, D, 500 m: n=1 / n=2 - 1", a / b - 1, "+.5f")
    a, b = (kerma_per_release("D", 300.0, "isolated", 1.0, n=k) for k in (1, 2))
    r.kv("grid check, ground, D, 300 m: n=1 / n=2 - 1", a / b - 1, "+.5f")
    r.line()
    r.line("Whole plume / half space of the ground concentration, class D, 1 MeV")
    rows = []
    for x in (100.0, 200.0, 300.0, 500.0, 1000.0, 2000.0, 5000.0):
        rows.append([f"{x:.0f}"] + [v for p in ("vented", "isolated")
                    for v in (ch.chi_q_at("D", x, p)[0], factors("D", x, p)[1.0])])
    r.table(["x m", "chi/Q stack", "factor", "chi/Q ground", "factor"], rows, ["s", ".3e", ".3g", ".3e", ".3g"])
    c.save(r, "cloud")


if __name__ == "__main__":
    main()
