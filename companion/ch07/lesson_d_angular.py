"""Lesson d-legendre: the angular flux psi(x, mu) of the LA-13511 Ua
critical slab (one speed, isotropic scattering, c = 1.30) from S_N, at the
centre and near the vacuum face, against its P1 reconstruction
phi/2 + (3/2) mu J and the P1 + P2 one. Also the large nearly pure
scatterer (c = 0.99) at mid-depth, where P1 is almost exact."""
from __future__ import annotations

import numpy as np

import common  # noqa: F401  (puts companion/ on sys.path)
import lib_d
from common import la13511, sn
from homayoun.report import Report, write_csv

POINTS = [0.02, 0.5, 0.98]          # x / rc


# [start: solve]
def reconstruct(mu, phi0, phi1, phi2):
    """Truncated Legendre series of psi (per unit mu), P1 and P1 + P2."""
    p1 = 0.5 * phi0 + 1.5 * mu * phi1
    return p1, p1 + 2.5 * phi2 * lib_d.legendre(2, mu)


def solve(cells=400, angles=32):
    b = la13511("Ua")
    mat = {"st": b["sigma_t"], "ss": b["sigma_s"],
           "nusf": b["nu"] * b["sigma_f"]}
    sl = sn.Slab([(b["rc_slab"], cells, mat)], angles)
    k, phi = sl.k_eigen("reflect")
    q = (sl.ss + sl.nusf / k) * phi
    mu, psi = lib_d.angular_flux(sl, q, "reflect")
    w = np.concatenate([sl.w[::-1], sl.w])        # weights in mu order
    out = []
    for u in POINTS:
        i = min(int(u * cells), cells - 1)
        col = psi[:, i]
        m0 = np.sum(w * col)
        m1 = np.sum(w * mu * col)
        m2 = np.sum(w * lib_d.legendre(2, mu) * col)
        p1, p2 = reconstruct(mu, m0, m1, m2)
        out.append((u, mu, col / m0, p1 / m0, p2 / m0, m1 / m0, m2 / m0))
    return k, out
# [end: solve]


def main():
    k, out = solve()
    r = Report()
    r.kv("k of the Ua slab (S32, 400 cells)", k, ".6f")
    r.line("psi_mu(x, mu) / phi(x): S_N and Legendre series")
    show = [0, 7, 15, 16, 24, 31]           # mu = -1 ... +1 (selected)
    for u, mu, s, p1, p2, j, f2 in out:
        r.line()
        r.line(f"x/rc = {u:.2f}:  J/phi = {j:.4f},  phi_2/phi = {f2:.4f}")
        mean = (1 + 2 * f2) / 3
        r.line(f"mean of mu^2 = {mean:.3f}; 1/3 over it = {1 / 3 / mean:.2f}")
        r.table(["mu", "S_N", "P1", "P1+P2"],
                [[mu[i], s[i], p1[i], p2[i]] for i in show],
                [".3f", ".4f", ".4f", ".4f"])
    r.save("companion/ch07/expected/lesson_d_angular.txt")
    rows = []
    mu = out[0][1]
    for i in range(len(mu)):
        rows.append([mu[i]] + [o[c][i] for o in (out[0], out[2])
                                for c in (2, 3)])
    write_csv("diagrams/data/ch07-d-angular.csv",
              ["mu", "c_sn", "c_p1", "e_sn", "e_p1"], rows)


if __name__ == "__main__":
    main()
