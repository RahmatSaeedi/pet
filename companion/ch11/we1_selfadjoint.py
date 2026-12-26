"""WE 11-1 (A): one-group self-adjointness.

The discrete one-group loss operator is a symmetric matrix (each face
couples two cells with the same conductance), so A^T = A, F^T = F and the
adjoint flux equals the flux, in a bare slab and in a reflected one. In two
groups the downscatter block makes A non-symmetric and phi+ differs from
phi, most of all in the reflector.
"""
from __future__ import annotations

import numpy as np

from common import model
from homayoun.report import Report
from slabs import bare_1g, reflected


def asym(M) -> float:
    """max |M - M^T| / max |M| (0 for a symmetric matrix)."""
    d = abs(M - M.T).max()
    return float(d / abs(M).max())


def compare(sol) -> float:
    """max over groups of max |phi_g - phi+_g|, each normalised to max 1."""
    mesh = sol["mesh"]
    d = 0.0
    for g in range(mesh.G):
        f = model.group(sol["phi"], mesh, g)
        a = model.group(sol["phia"], mesh, g)
        d = max(d, float(np.max(np.abs(f / f.max() - a / a.max()))))
    return d


def hand_integrals(m, a, n=20001):
    """<u, L v> and <L u, v> for L = -D d2/dx2 + Sa on [0, a] with
    u = sin(pi x / a) and v = x (a - x) (both zero at the faces) or v = x
    (not zero at x = a). Trapezoid rule on n points; analytic values and
    the boundary term D [u v' - v u'] from 0 to a for comparison."""
    D, sa = m.D[0], m.sa[0]
    x = np.linspace(0.0, a, n)
    u = np.sin(np.pi * x / a)
    Lu = (D * (np.pi / a) ** 2 + sa) * u
    out = []
    for name, v, Lv in (("x(a-x)", x * (a - x), 2 * D + sa * x * (a - x)),
                        ("x", x, sa * x)):
        uLv = np.trapezoid(u * Lv, x)
        Luv = np.trapezoid(Lu * v, x)
        d = uLv - Luv
        out.append((name, uLv, Luv, d if abs(d) > 1e-6 * abs(uLv) else 0.0))
    analytic = (4 * a * D / np.pi + sa * 4 * a ** 3 / np.pi ** 3,
                -D * np.pi)
    return out, analytic


# [start: solve]
def solve():
    out = []
    _, _, bare = bare_1g()
    for label, mesh in [("1g bare", bare), ("1g reflected", reflected(1)[0]),
                        ("2g reflected", reflected(2)[0])]:
        s = model.solve(mesh)
        out.append((label, s["k"], s["ka"], asym(s["A"]), asym(s["F"]),
                    compare(s)))
    # two groups: thermal flux and thermal importance, centre and reflector
    mesh, (xl, xr), _ = reflected(2)
    s = model.solve(mesh)
    f2 = model.group(s["phi"], mesh, 1)[0]
    a2 = model.group(s["phia"], mesh, 1)[0]
    a1 = model.group(s["phia"], mesh, 0)[0]
    x = mesh.xc() - (xl + xr) / 2              # distance from the centre
    centre = mesh.cell((xl + xr) / 2)
    refl = int(np.argmax(np.where(x < -(xr - xl) / 2, f2, 0)))
    pts = [(lab, x[c], f2[c] / f2[centre], a2[c] / a2[centre],
            a1[c] / a1[centre])
           for lab, c in [("core centre", centre), ("reflector peak", refl)]]
    return out, pts
# [end: solve]


def main():
    out, pts = solve()
    r = Report()
    r.table(["problem", "k", "k adjoint", "asym A", "asym F", "|phi-phi+|"],
            [list(o) for o in out], ["s", ".6f", ".6f", ".1e", ".1e", ".2e"])
    r.line()
    r.line("Two groups, values relative to the core centre:")
    r.table(["point", "x cm", "phi2", "phi2+", "phi1+"],
            [list(p) for p in pts], ["s", ".2f", ".3f", ".3f", ".3f"])
    m, a, _ = bare_1g()
    ints, (ana, bterm) = hand_integrals(m, a)
    r.line()
    r.line(f"Hand integrals on [0, {a:g}] cm, u = sin(pi x/a),")
    r.line(f"  D = {m.D[0]:.4f} cm, Sa = {m.sa[0]:.6f} 1/cm:")
    r.table(["v", "<u, L v>", "<L u, v>", "difference"],
            [list(t) for t in ints], ["s", ".6f", ".6f", ".6f"])
    r.kv("analytic <u, L v>, v = x(a-x)", ana, ".6f")
    r.kv("boundary term -D pi, v = x", bterm, ".6f")
    r.save("companion/ch11/expected/we1_selfadjoint.txt")


if __name__ == "__main__":
    main()
