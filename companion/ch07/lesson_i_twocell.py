"""Lesson i-power: power iteration written out on a TWO-cell model of the
half of a bare U-235/graphite slab (Lamarsh Example 6.8 composition) of
extrapolated thickness 300 cm, flux zero at the extrapolated face. The two
exact eigenvalues come from a quadratic; the iteration is followed by hand
for a few steps and its error ratio is compared with k2/k1."""
from __future__ import annotations

from common import lamarsh_example, lamarsh_u_graphite, model
from homayoun.report import Report
import lib_i

A_EXT = 300.0
N_IT = 12


def build():
    c = lamarsh_u_graphite(lamarsh_example("ex6_8")["rho_U235"])
    h = A_EXT / 2 / 2
    dt = lib_i.face_coupling(c["D"], h, c["D"], h)
    cb = lib_i.boundary_coupling(c["D"], h, None)
    sah = c["sa"] * h
    a = [[sah + dt, -dt], [-dt, sah + dt + cb]]
    f = [c["nusf"] * h, c["nusf"] * h]
    return c, h, dt, cb, a, f


# [start: iterate]
def iterate(a, f, s, n_it):
    """Power iteration on two cells: s is the fission source."""
    rows = []
    for _ in range(n_it):
        det = a[0][0] * a[1][1] - a[0][1] * a[1][0]
        phi = [(s[0] * a[1][1] - a[0][1] * s[1]) / det,
               (a[0][0] * s[1] - a[1][0] * s[0]) / det]
        new = [f[0] * phi[0], f[1] * phi[1]]      # next generation
        k = sum(new) / sum(s)                     # generation ratio
        s = [x / sum(new) for x in new]           # normalize to 1
        rows.append((k, s[0], s[1]))
    return rows
# [end: iterate]


def main():
    c, h, dt, cb, a, f = build()
    k1, k2 = lib_i.eig2_k(a, f)
    rows = iterate(a, f, [0.5, 0.5], N_IT)
    check = lib_i.power_steps2(a, f, [0.5, 0.5], N_IT)
    assert all(abs(x[0] - y[0]) < 1e-14 for x, y in zip(rows, check))
    r = Report()
    r.line("Bare slab, extrapolated 300 cm, half on 2 cells of 75 cm")
    r.kv("Sa h", c["sa"] * h, ".6f")
    r.kv("D/h (inner face)", dt, ".6f", "")
    r.kv("2D/h (face with phi = 0)", cb, ".6f", "")
    r.kv("nuSf h", f[0], ".6f")
    r.line("A = [[%.6f, %.6f], [%.6f, %.6f]]" % (a[0][0], a[0][1],
                                                  a[1][0], a[1][1]))
    r.kv("k1 of the 2-cell problem", k1, ".6f")
    r.kv("k2 of the 2-cell problem", k2, ".6f")
    r.kv("k2/k1", k2 / k1, ".6f")
    r.kv("analytic k of the slab", model.slab_mode_k(
        c["nusf"], c["sa"], c["D"], A_EXT, 1), ".6f")
    r.line()
    r.table(["it", "k", "s1", "s2", "k - k1", "ratio"],
            [[i + 1, k, s1, s2, k - k1,
              (k - k1) / (rows[i - 1][0] - k1) if i > 0 else "-"]
             for i, (k, s1, s2) in enumerate(rows)],
            ["d", ".6f", ".6f", ".6f", "+.2e", ".4f"])
    r.line("ratio = (k_n - k1) / (k_(n-1) - k1); start s = (0.5, 0.5)")
    r.save("companion/ch07/expected/lesson_i_twocell.txt")


if __name__ == "__main__":
    main()
