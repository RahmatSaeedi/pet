"""WE 7-5 (N): 1-D finite-difference diffusion with power iteration.

Part A: bare U-235/graphite slab (Lamarsh Example 6.8 composition): k
against the mesh, observed order, Richardson extrapolation, against the
analytic one-group k. Part B: the same composition as a sphere in a thick
graphite reflector: critical radius from FD (root search on k = 1) against
the analytic one-group result and Lamarsh's 268 cm (bare: 322 cm)."""
from __future__ import annotations

import math

from scipy.optimize import brentq

from common import ex, lamarsh_example, lamarsh_u_graphite, model, moderator
from homayoun.report import Report

CELLS = [10, 20, 40, 80, 160, 320]
HALF = float(ex("test_problems")["we5_slab_half_cm"])   # slab half, cm
REFL = float(ex("test_problems")["we5_reflector_cm"])   # reflector, cm


# [start: solve]
def core():
    c = lamarsh_u_graphite(lamarsh_example("ex6_8")["rho_U235"])
    return c, {"D": c["D"], "sa": c["sa"], "nusf": c["nusf"]}


def slab_study():
    c, mat = core()
    dx = model.extrapolation_distance(c["D"])
    exact = model.k_one_group(c["nusf"], c["sa"], c["D"],
                              model.buckling("slab", 2 * (HALF + dx)))
    rows = []
    for n in CELLS:
        mesh = model.Mesh("slab", [(HALF + dx, n, mat)])
        k = model.power_iteration(mesh, "reflect", "zero", tol_k=1e-12)["k"]
        rows.append((n, (HALF + dx) / n, k, k - exact))
    return exact, rows


def k_reflected_sphere(radius, per_cm=1.0):
    c, mat = core()
    g = moderator("graphite")
    refl = {"D": g["D_cm"], "sa": g["sigma_a_cm"]}
    dx = model.extrapolation_distance(g["D_cm"])
    mesh = model.Mesh("sph", [(radius, int(radius * per_cm), mat),
                              (REFL + dx, int(REFL * per_cm), refl)])
    return model.power_iteration(mesh, "reflect", "zero", tol_k=1e-10,
                                 shift=c["kinf"])["k"]


def sphere_study():
    c, mat = core()
    g = moderator("graphite")
    r_fd = brentq(lambda r: k_reflected_sphere(r) - 1.0, 150.0, 320.0,
                  xtol=0.01)
    b = math.sqrt(model.material_buckling(c["kinf"], c["L2"]))
    r_an = brentq(lambda r: b / math.tan(b * r) + 1 / g["L_cm"], 1.0,
                  0.999 * math.pi / b)          # infinite reflector, D_c = D_r
    r_bare = math.pi / b - model.extrapolation_distance(c["D"])
    return r_fd, r_an, r_bare
# [end: solve]


def main():
    exact, rows = slab_study()
    r = Report()
    c, _ = core()
    r.kv("core L = sqrt(L^2)", c["L2"] ** 0.5, ".1f", "cm")
    r.line(f"A. Bare slab, physical half-thickness {HALF:.0f} cm")
    r.kv("analytic one-group k", exact, ".7f")
    r.table(["cells", "h cm", "k (FD)", "k - k_exact"], [list(x) for x in rows],
            ["d", ".3f", ".7f", ".2e"])
    h = [x[1] for x in rows[2:]]
    e = [abs(x[3]) for x in rows[2:]]
    r.kv("observed order of the k error", model.order_of_accuracy(h, e), ".3f")
    k_r = model.richardson(rows[2][2], rows[3][2])
    r.kv("Richardson from 40 and 80 cells", k_r, ".7f")
    r.kv("Richardson error", k_r - exact, ".2e")
    r_fd, r_an, r_bare = sphere_study()
    ex = lamarsh_example("ex6_8")
    r.line()
    r.line(f"B. Sphere in a {REFL:.0f} cm graphite reflector (k = 1)")
    r.kv("critical core radius, FD", r_fd, ".1f", "cm")
    r.kv("analytic, infinite reflector", r_an, ".1f", "cm")
    r.kv("Lamarsh Example 6.8", ex["R_refl_cm"], ".0f", "cm")
    r.kv("bare sphere (R_ext - d)", r_bare, ".1f", "cm")
    r.kv("reflector savings (analytic)", r_bare - r_an, ".1f", "cm")
    r.save("companion/ch07/expected/we5_fd_power.txt")


if __name__ == "__main__":
    main()
