"""Lesson e-tunnel: a proton tunnelling through a rectangular barrier.

The Schroedinger equation psi'' = (2 m c^2/(hbar c)^2) (V - E) psi is
integrated numerically (RK4, complex) from the transmitted side back to the
incident side, and the transmission probability T = 1/|A|^2 is compared
with the thick-barrier formula T = 16 (E/V0)(1 - E/V0) exp(-2 kappa d)
derived in the text. Units: MeV, fm.

Outputs: expected/tunnel.txt, diagrams/data/ch03-tunnel.csv
"""
from __future__ import annotations

import cmath
import math

import common  # noqa: F401
from common import model, Report, write_csv

MP = model.mass_mev("p") - model.ME     # proton (bare) rest energy, MeV
E_CASE, V0_CASE = 3.0, 6.0              # MeV (teaching case)
WIDTHS = [1.0, 2.0, 4.0, 6.0, 8.0, 10.0]  # fm
D_FIG = 3.0                             # fm, barrier of the figure


def kappa(e, v0, mc2=MP):
    return model.kappa(e, v0, mc2)


def t_thick(e, v0, d, mc2=MP):
    return model.t_thick(e, v0, d, mc2)


def t_numeric(e, v0, d, mc2=MP):
    return model.t_numeric(e, v0, d, mc2)


def t_closed(e, v0, d, mc2=MP):
    """Exact rectangle: 1/T = 1 + V0^2 sinh^2(kappa d)/(4 E (V0 - E))."""
    sh = math.sinh(kappa(e, v0, mc2) * d)
    return 1.0 / (1.0 + v0 ** 2 * sh ** 2 / (4.0 * e * (v0 - e)))


def wave(e, v0, d, mc2=MP, n=600):
    """Re(psi) on [-3d, 2d] scaled to a unit incident wave (figure)."""
    c = 2.0 * mc2 / model.HBARC ** 2
    k = math.sqrt(c * e)
    q = kappa(e, v0, mc2)
    # inside: psi = a e^{-q x} + b e^{q x}; matched to t e^{ik(x-d)} at d
    t = 1.0 + 0j
    a = t * (q - 1j * k) / (2 * q) * cmath.exp(q * d)
    b = t * (q + 1j * k) / (2 * q) * cmath.exp(-q * d)
    psi0, dpsi0 = a + b, -q * a + q * b
    ainc = 0.5 * (psi0 + dpsi0 / (1j * k))
    bref = 0.5 * (psi0 - dpsi0 / (1j * k))
    rows = []
    x0, x1 = -3.0 * d, 2.0 * d
    for i in range(n + 1):
        x = x0 + (x1 - x0) * i / n
        if x < 0:
            p = ainc * cmath.exp(1j * k * x) + bref * cmath.exp(-1j * k * x)
        elif x <= d:
            p = a * math.exp(-q * x) + b * math.exp(q * x)
        else:
            p = t * cmath.exp(1j * k * (x - d))
        rows.append([x, (p / ainc).real, abs(p / ainc) ** 2])
    return rows


def main() -> None:
    e, v0 = E_CASE, V0_CASE
    r = Report()
    r.line(f"Proton (m c^2 = {MP:.3f} MeV), E = {e:g} MeV, rectangular "
           f"barrier V0 = {v0:g} MeV")
    r.kv("kappa inside the barrier", kappa(e, v0), ".4f", "1/fm")
    r.kv("wave number outside, k", math.sqrt(2 * MP * e) / model.HBARC,
         ".4f", "1/fm")
    r.line()
    rows = []
    for d in WIDTHS:
        tn, tt = t_numeric(e, v0, d), t_thick(e, v0, d)
        rows.append([d, 2 * kappa(e, v0) * d, tn, tt, tt / tn])
    r.table(["d fm", "2 kappa d", "T numeric", "T thick", "thick/num"],
            rows, [".1f", ".3f", ".4e", ".4e", ".3f"])
    r.kv("closed form T, d = 4 fm", t_closed(e, v0, 4.0), ".4e")
    r.line()
    r.line("Same barrier (d = 4 fm), proton energy varied")
    rows = []
    for ee in (1.0, 2.0, 3.0, 4.0, 5.0):
        rows.append([ee, t_numeric(ee, v0, 4.0), t_thick(ee, v0, 4.0)])
    r.table(["E MeV", "T numeric", "T thick"], rows, [".1f", ".4e", ".4e"])
    r.line()
    r.line("Same barrier (d = 4 fm, E = 3 MeV): a deuteron and an alpha")
    for name, mc2 in (("deuteron", model.mass_mev("d") - model.ME),
                      ("alpha", model.mass_mev("a") - 2 * model.ME)):
        r.kv(f"T numeric, {name}", t_numeric(e, v0, 4.0, mc2), ".4e")
    r.save("companion/ch03/expected/tunnel.txt")
    write_csv("diagrams/data/ch03-tunnel.csv", ["x", "re", "abs2"],
              wave(e, v0, D_FIG))
    # WKB slicing of the Coulomb barrier p + Ni-64 at E = 3 MeV (figure):
    # slice edges between R = 6.0 fm and the turning point b, and the
    # barrier height at each slice centre (1.44 Z / r, Z = 28)
    r_in, z, e_b = 6.0, 28, 3.0
    b = model.E2 * z / e_b
    n = 8
    edges = [r_in + (b - r_in) * k / n for k in range(n + 1)]
    rows = [[x0, model.E2 * z / (0.5 * (x0 + x1))]
            for x0, x1 in zip(edges[:-1], edges[1:])]
    rows.append([edges[-1], rows[-1][1]])
    write_csv("diagrams/data/ch03-wkb-slices.csv", ["x", "v"], rows)


if __name__ == "__main__":
    main()
