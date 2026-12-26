"""Lesson i-fd: the 30 cm water slab with a uniform source (the slab of
lesson c-continuity and WE 7-4) on THREE cells of its half, solved step by
step: matrix entries, the Thomas forward sweep, back substitution, the
cell balance, and the comparison with the exact solution and with model.py.
"""
from __future__ import annotations

import numpy as np

from common import ex, model, moderator
from homayoun.report import Report
import fd_order
import lib_i

N_CELLS = 3


# [start: solve]
def solve(n=N_CELLS):
    w = moderator("H2O")
    p = ex("albedo_slab")
    half, s = p["thickness_cm"] / 2, p["source_per_cm3_s"]
    d, sa = w["D_cm"], w["sigma_a_cm"]
    h = half / n
    dt = lib_i.face_coupling(d, h, d, h)          # inner faces
    cb = lib_i.boundary_coupling(d, h, 0.5)       # Marshak face
    lo = [0.0] + [-dt] * (n - 1)
    up = [-dt] * (n - 1) + [0.0]
    di = [sa * h + dt * ((i > 0) + (i < n - 1)) for i in range(n)]
    di[-1] += cb
    rhs = [s * h] * n
    cp, dp, x = lib_i.thomas_steps(lo, di, up, rhs)
    mesh = model.Mesh("slab", [(half, n, {"D": d, "sa": sa, "s": s})])
    ref = model.solve_fixed_source(mesh, "reflect", "marshak")
    exact = fd_order.exact(mesh.x, s, d, sa, half, "marshak")
    return dict(h=h, dt=dt, cb=cb, lo=lo, di=di, up=up, rhs=rhs, cp=cp,
                dp=dp, x=x, ref=ref, exact=exact, xc=mesh.x, s=s, sa=sa)
# [end: solve]


def main():
    r3 = solve()
    r = Report()
    r.line("Water half-slab 15 cm, S = 1e6 1/(cm3 s), 3 cells, Marshak face")
    r.kv("cell width h", r3["h"], ".1f", "cm")
    r.kv("inner face coupling D/h", r3["dt"], ".5f", "(no unit)")
    r.kv("Marshak face coupling", r3["cb"], ".6f", "(no unit)")
    r.kv("absorption per cell Sa h", r3["sa"] * r3["h"], ".5f", "")
    r.kv("source per cell S h", r3["rhs"][0], ".3e", "1/(cm2 s)")
    r.line()
    r.line("Matrix rows (lower, diagonal, upper) and the Thomas sweep")
    r.table(["i", "lower", "diag", "upper", "c' i", "d' i"],
            [[i + 1, r3["lo"][i], r3["di"][i], r3["up"][i], r3["cp"][i],
              r3["dp"][i]] for i in range(N_CELLS)],
            ["d", ".5f", ".6f", ".5f", ".6f", ".5e"])
    r.line()
    u = r3["s"] / r3["sa"]
    r.table(["i", "x cm", "phi hand", "phi model", "phi exact", "error"],
            [[i + 1, r3["xc"][i], r3["x"][i], r3["ref"][i], r3["exact"][i],
              (r3["x"][i] - r3["exact"][i]) / u] for i in range(N_CELLS)],
            ["d", ".1f", ".5e", ".5e", ".5e", "+.4f"])
    r.line("error = (phi hand - phi exact) / (S/Sa); S/Sa = "
           f"{u:.4e}")
    leak = r3["cb"] * r3["x"][-1]
    absorbed = sum(r3["sa"] * r3["h"] * v for v in r3["x"])
    r.kv("leakage through the face", leak, ".4e", "1/(cm2 s)")
    r.kv("absorption, 3 cells", absorbed, ".4e", "1/(cm2 s)")
    r.kv("production S a/2", r3["s"] * 15.0, ".4e", "1/(cm2 s)")
    r.line()
    r.line("Finer meshes (phi of the cell next to the face / (S/Sa))")
    rows = []
    for n in (3, 6, 30, 300):
        rn = solve(n)
        rows.append([n, rn["h"], rn["x"][-1] / u, rn["exact"][-1] / u,
                     rn["cb"] * rn["x"][-1]])
    r.table(["cells", "h cm", "phi last", "exact there", "leakage"],
            rows, ["d", ".2f", ".4f", ".4f", ".4e"])
    r.save("companion/ch07/expected/lesson_i_threecell.txt")
    assert np.allclose(r3["x"], r3["ref"], rtol=1e-12)


if __name__ == "__main__":
    main()
