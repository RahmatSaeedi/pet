"""Lessons e-equation, e-plane, e-point, e-moderators: numbers of the
diffusion-equation lessons.

A. uniform infinite water: flux S/Sigma_a and the time scale 1/(v0 Sigma_a);
   residual of the steady diffusion equation for the point-source kernel,
   with the radial Laplacian taken by finite differences.
B. plane source S_p = 1 n/(cm2 s) in water and HRR graphite (1.7 g/cm3):
   phi(0) = S_p L/(2D), the fraction absorbed beyond x, and a numerical
   check that all neutrons are absorbed somewhere.
C. point source: moments of the absorption-distance density
   p(r) = r exp(-r/L)/L^2 by quadrature (mean 2L, mean square 6L^2).
D. random-walk reading of L^2: steps of l_tr, l_a/l_tr steps,
   <r2> = 2 l_tr l_a = 6 L^2.
Writes diagrams/data/ch07-e-plane.csv."""
from __future__ import annotations

import math

import numpy as np
from scipy.integrate import quad

from common import data, element, graphite_hrr, model, moderator
from homayoun.report import Report, write_csv


def v0_cm_s():
    """Speed of a 0.0253 eV neutron from m_n c^2 (CODATA 2018), cm/s."""
    mn = data.constant("m_n_c2_MeV") * 1e6
    return data.constant("c_m_per_s") * math.sqrt(2 * 0.0253 / mn) * 100


def media():
    w = moderator("H2O")
    dg, sag, lg = graphite_hrr()
    return [("H2O", w["D_cm"], w["sigma_a_cm"]),
            ("C 1.7", dg, sag)]


# [start: solve]
def residual_point(r, d, sa, h=1e-3):
    """D (1/r^2) d/dr (r^2 dphi/dr) - Sigma_a phi for the point kernel
    (S0 = 1), radial Laplacian by central differences of step h."""
    ell = math.sqrt(d / sa)

    def phi(x):
        return float(model.point_source_flux(x, 1.0, d, ell))

    def flux_out(x):                      # r^2 dphi/dr at x
        return x * x * (phi(x + h / 2) - phi(x - h / 2)) / h
    lap = (flux_out(r + h / 2) - flux_out(r - h / 2)) / h / (r * r)
    return d * lap, sa * phi(r)


def plane_rows(xs):
    out = []
    for name, d, sa in media():
        ell = math.sqrt(d / sa)
        phi0 = float(model.plane_source_flux(0.0, 1.0, d, ell))
        total, _ = quad(lambda x: sa * float(
            model.plane_source_flux(x, 1.0, d, ell)), -60 * ell, 60 * ell,
            points=[0.0], limit=200)
        out.append((name, ell, phi0, [math.exp(-x / ell) for x in xs],
                    total))
    return out


def point_moments(ell):
    p = lambda r: r * math.exp(-r / ell) / ell ** 2   # noqa: E731
    m0 = quad(p, 0, 80 * ell)[0]
    m1 = quad(lambda r: r * p(r), 0, 80 * ell)[0]
    m2 = quad(lambda r: r * r * p(r), 0, 80 * ell)[0]
    return m0, m1, m2


def random_walk(d, sa):
    l_tr, l_a = 3.0 * d, 1.0 / sa
    return l_tr, l_a, l_a / l_tr, 2.0 * l_tr * l_a, 6.0 * d / sa
# [end: solve]


def main():
    r = Report()
    w = moderator("H2O")
    s = 1.0e6
    v0 = v0_cm_s()
    r.line("A. Uniform source in infinite water (S = 1e6 per cm3 s)")
    r.kv("phi = S/Sigma_a", s / w["sigma_a_cm"], ".4e", "1/(cm2 s)")
    vbar = v0 / model.maxwell_factor()
    e = element("H2O")
    r.kv("speed v0 at 0.0253 eV", v0, ".4e", "cm/s")
    r.kv("Maxwellian mean speed vbar", vbar, ".4e", "cm/s")
    r.kv("time scale 1/(vbar Sa_bar)", 1 / (vbar * w["sigma_a_cm"]), ".3e",
         "s")
    r.kv("same, 1/(v0 Sa(v0)), II.3", 1 / (v0 * e["N"] * e["sigma_a"]),
         ".3e", "s")
    r.line("Point kernel in water: steady diffusion equation by FD")
    rows = []
    for x in (1.0, 5.0, 10.0):
        lap, ab = residual_point(x, w["D_cm"], w["sigma_a_cm"])
        rows.append([x, lap, ab, (lap - ab) / ab])
    r.table(["r cm", "D lap phi", "Sa phi", "rel diff"], rows,
            [".0f", ".5e", ".5e", ".1e"])
    r.save("companion/ch07/expected/lesson_e_equation.txt")
    r = Report()
    xs = [1.0, 5.0, 10.0, 30.0]
    r.line("B. Plane source S_p = 1 n/(cm2 s); fraction absorbed beyond x")
    pr = plane_rows(xs)
    r.table(["medium", "L cm", "phi(0)"] + [f"x={x:g}" for x in xs]
            + ["absorbed"],
            [[n, ell, p0] + fr + [t] for n, ell, p0, fr, t in pr],
            ["s", ".2f", ".3f"] + [".3e"] * len(xs) + [".6f"])
    r.line("phi(0) = S_p L/(2D) in 1/(cm2 s); 'absorbed' = integral of")
    r.line("Sigma_a phi over all x (must be 1)")
    r.save("companion/ch07/expected/lesson_e_plane.txt")
    r = Report()
    r.line("C. Point source in water: moments of p(r) = r e^(-r/L)/L^2")
    ell = w["L_cm"]
    m0, m1, m2 = point_moments(ell)
    r.kv("integral of p(r)", m0, ".6f")
    r.kv("<r> numeric / 2L", m1 / (2 * ell), ".6f")
    r.kv("<r2> numeric", m2, ".3f", "cm2")
    r.kv("6 L^2", 6 * ell * ell, ".3f", "cm2")
    r.table(["r/L", "beyond (1+u)e^-u"],
            [[u, model.absorbed_beyond(u * ell, ell)] for u in (1, 2, 3)],
            [".0f", ".4f"])
    r.save("companion/ch07/expected/lesson_e_point.txt")
    r = Report()
    r.line("D. Random walk: steps l_tr = 3D, absorbed after l_a/l_tr steps")
    rw = []
    for name in ("H2O", "Be", "graphite"):
        m = moderator(name)
        rw.append([name] + list(random_walk(m["D_cm"], m["sigma_a_cm"])))
    dg, sag, _ = graphite_hrr()
    rw.append(["C 1.7"] + list(random_walk(dg, sag)))
    r.table(["medium", "l_tr cm", "l_a cm", "steps", "2 ltr la", "6 L2"],
            rw, ["s", ".3f", ".1f", ".1f", ".1f", ".1f"])
    e = element("H2O")
    r.kv("water, real collisions St/Sa (II.3)",
         (e["sigma_s"] + e["sigma_a"]) / e["sigma_a"], ".1f")
    r.save("companion/ch07/expected/lesson_e_walk.txt")

    grid = np.linspace(0.0, 60.0, 241)
    rows = []
    for x in grid:
        rows.append([x] + [float(model.plane_source_flux(
            x, 1.0, d, math.sqrt(d / sa))) for _, d, sa in media()])
    write_csv("diagrams/data/ch07-e-plane.csv", ["x", "h2o", "c17"], rows)


if __name__ == "__main__":
    main()
