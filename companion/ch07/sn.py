"""One-speed slab transport by discrete ordinates (S_N), isotropic scattering.

A verification tool for Chapter 7, not a design code. Space: step-
characteristic cells (exact for a flat source in a cell, always positive).
Angle: double-Gauss S_N. Instead of source iteration (slow when the
scattering ratio is near one) the program builds the sweep response matrix
T, the scalar flux produced in every cell by a unit isotropic emission
density in every cell, and solves the linear problems directly:

    fixed source:  (I - T Sigma_s) phi = T S + phi_b
    eigenvalue:    (I - T Sigma_s) phi = (1/k) T nuSigma_f phi

Left boundary: 'vacuum', 'reflect' or an incoming isotropic angular flux
(float). Right boundary: vacuum. Units cm, cm^-1.
"""
from __future__ import annotations

import numpy as np


def quadrature(n: int, double: bool = True):
    """S_N cosines and weights for mu > 0 (the full set's weights sum to 2).
    double=True: double-Gauss (Gauss-Legendre on each half range, N/2
    points), much better than full-range Gauss at vacuum boundaries of a
    slab, where the angular flux jumps at mu = 0."""
    if double:
        x, w = np.polynomial.legendre.leggauss(n // 2)
        return 0.5 * (x + 1.0), 0.5 * w
    mu, w = np.polynomial.legendre.leggauss(n)
    keep = mu > 0
    return mu[keep], w[keep]


class Slab:
    """regions: list of (width_cm, n_cells, material dict st, ss, nusf, s)."""

    def __init__(self, regions, n_angles: int = 16, double: bool = True):
        h, st, ss, nf, s = [], [], [], [], []
        for width, n, m in regions:
            h += [width / n] * n
            st += [m["st"]] * n
            ss += [m.get("ss", 0.0)] * n
            nf += [m.get("nusf", 0.0)] * n
            s += [m.get("s", 0.0)] * n
        self.h = np.array(h)
        self.st, self.ss = np.array(st), np.array(ss)
        self.nusf, self.s = np.array(nf), np.array(s)
        self.n = len(h)
        self.edges = np.concatenate([[0.0], np.cumsum(self.h)])
        self.x = 0.5 * (self.edges[1:] + self.edges[:-1])
        self.mu, self.w = quadrature(n_angles, double)

    def _sweep(self, q, left="vacuum", psi_left=0.0):
        """Scalar flux (columns of q are independent problems). q: isotropic
        emission density (n, m). Returns phi (n, m)."""
        n = self.n
        q = np.atleast_2d(q.T).T if q.ndim == 1 else q
        phi = np.zeros_like(q, dtype=float)
        exit_left = []
        for mu, w in zip(self.mu, self.w):          # mu < 0: right to left
            tau = self.st * self.h / mu
            e = np.exp(-tau)
            psi = np.zeros(q.shape[1])
            for i in range(n - 1, -1, -1):
                qi = q[i] / (2.0 * self.st[i])
                out = psi * e[i] + qi * (1.0 - e[i])
                avg = qi + (psi - out) / tau[i]
                phi[i] += w * avg
                psi = out
            exit_left.append(psi)
        for k, (mu, w) in enumerate(zip(self.mu, self.w)):  # mu > 0
            tau = self.st * self.h / mu
            e = np.exp(-tau)
            if left == "reflect":
                psi = exit_left[k].copy()
            elif left == "vacuum":
                psi = np.zeros(q.shape[1])
            else:
                psi = np.full(q.shape[1], float(psi_left))
            for i in range(n):
                qi = q[i] / (2.0 * self.st[i])
                out = psi * e[i] + qi * (1.0 - e[i])
                avg = qi + (psi - out) / tau[i]
                phi[i] += w * avg
                psi = out
        return phi

    def moments(self, q, left="vacuum"):
        """Legendre moments phi_l = int P_l(mu) psi dmu, l = 0, 1, 2 (cell
        averages) for ONE isotropic emission density q (total, n/cm3 s)."""
        n = self.n
        out = np.zeros((3, n))
        p = [lambda m: 1.0, lambda m: m, lambda m: 0.5 * (3 * m * m - 1)]
        exit_left = []
        for sign in (-1.0, 1.0):
            for k, (mu, w) in enumerate(zip(self.mu, self.w)):
                tau = self.st * self.h / mu
                e = np.exp(-tau)
                if sign < 0:
                    psi, cells = 0.0, range(n - 1, -1, -1)
                else:
                    psi = exit_left[k] if left == "reflect" else 0.0
                    cells = range(n)
                for i in cells:
                    qi = q[i] / (2.0 * self.st[i])
                    o = psi * e[i] + qi * (1.0 - e[i])
                    avg = qi + (psi - o) / tau[i]
                    for ell in range(3):
                        out[ell, i] += w * p[ell](sign * mu) * avg
                    psi = o
                if sign < 0:
                    exit_left.append(psi)
        return out

    def response(self, left="vacuum"):
        """T: phi = T q for isotropic emission q (homogeneous boundaries)."""
        if not hasattr(self, "_T") or self._T_left != left:
            self._T = self._sweep(np.eye(self.n), left)
            self._T_left = left
        return self._T

    def fixed_source(self, left="vacuum", psi_left: float = 0.0):
        """Scalar flux for the external source s (and an incoming isotropic
        angular flux psi_left on the left face if left is a float)."""
        lft = "vacuum" if not isinstance(left, str) else left
        t = self.response(lft)
        rhs = t @ self.s
        if not isinstance(left, str):
            rhs = rhs + self._sweep(np.zeros((self.n, 1)), "flux",
                                    psi_left=float(left))[:, 0]
        a = np.eye(self.n) - t * self.ss[None, :]
        return np.linalg.solve(a, rhs)

    def source_iteration(self, left="vacuum", tol=1e-6, max_it=100000):
        """Classical source iteration for the fixed-source problem: sweep
        with the scattering source of the previous iterate. Each sweep adds
        one more generation of scattered neutrons, so the error falls by
        about the scattering ratio c per iteration. Returns (phi, iterations)."""
        phi = np.zeros(self.n)
        for it in range(1, max_it + 1):
            q = self.ss * phi + self.s
            new = self._sweep(q, left)[:, 0]
            err = np.max(np.abs(new - phi)) / np.max(np.abs(new))
            phi = new
            if err < tol:
                return phi, it
        return phi, max_it

    def k_eigen(self, left="vacuum", tol=1e-11, max_it=5000):
        """Dominant k by power iteration with a direct inner solve."""
        t = self.response(left)
        a = np.eye(self.n) - t * self.ss[None, :]
        lu = np.linalg.inv(a) @ (t * self.nusf[None, :])
        phi = np.ones(self.n)
        k = 1.0
        for _ in range(max_it):
            new = lu @ phi
            k_new = (self.nusf * new * self.h).sum() / (self.nusf * phi * self.h).sum()
            new /= np.max(new)
            done = abs(k_new - k) < tol
            k, phi = k_new, new
            if done:
                break
        return k, phi

    def current_right(self, phi):
        """Net leakage per unit area through the right face equals the
        source minus absorption (balance), used for checks."""
        absorbed = ((self.st - self.ss) * phi * self.h).sum()
        return (self.s * self.h).sum() - absorbed
