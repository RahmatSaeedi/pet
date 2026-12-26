"""Chapter 33, layered walls with weight control.

One transport kernel, three questions of the chapter:

  plane_wall()        a wide parallel beam falls square on a wall made of any
                      layers; every photon that leaves the back face is counted
                      with its energy and direction, those that never collided
                      apart from those that did (lesson c2, the opening puzzle);
  point_through()     a point source in front of a layered wall and a point
                      detector behind it, both in the open: every collision
                      sends its expected share to the detector (WE 33-1);
  slab_window()       the one-speed slab of lesson h-vr with a weight window.

Weight rule (lesson h-vr).  At depth z the target weight is 1/I(z); a photon of
weight w is replaced by n = floor(w I + u) copies of weight 1/I, u uniform in
[0, 1): the expected total weight stays w, whatever I is.  The physics list is
the one of model.py (Klein-Nishina on free electrons, photoelectric absorbed on
the spot, pair production re-born as 0.511 MeV with weight 2; no coherent
scattering, fluorescence or bremsstrahlung).
"""
from __future__ import annotations

import math

import numpy as np

import model as m
from model import ME_C2


class Wall:
    """Plane layers [(Medium, thickness_cm), ...] from z = 0."""

    def __init__(self, layers, E0):
        self.media = [a for a, _ in layers]
        self.t = np.array([b for _, b in layers], dtype=float)
        self.z = np.concatenate([[0.0], np.cumsum(self.t)])
        self.mu0 = np.array([float(a.mu(E0)) for a in self.media])
        self.x0 = np.concatenate([[0.0], np.cumsum(self.mu0 * self.t)])
        self.T, self.X, self.E0 = self.z[-1], self.x0[-1], E0

    def layer(self, z):
        return np.clip(np.searchsorted(self.z, z, side="right") - 1, 0, len(self.t) - 1)

    def depth(self, z):
        """Mean free paths of the source energy from the front face to z."""
        return np.interp(z, self.z, self.x0)

    def mus(self, E, kind="total"):
        return np.stack([a.mu(E, kind) for a in self.media])        # layer, photon

    def fly(self, z, uz, E, rng):
        """New depth after one free flight; outside [0, T] means the photon left.
        Works with the optical coordinate of each photon's own energy."""
        mu = self.mus(E)
        edge = np.vstack([np.zeros(E.size), np.cumsum(mu * self.t[:, None], axis=0)])
        j = self.layer(z)
        q = np.arange(E.size)
        here = edge[j, q] + mu[j, q] * (z - self.z[j])
        new = here - np.log(rng.uniform(size=E.size)) * uz
        out = np.where(new >= edge[-1], self.T + 1.0, np.where(new <= 0.0, -1.0, 0.0))
        k = np.clip((new[None, :] >= edge).sum(axis=0) - 1, 0, len(self.t) - 1)
        zin = self.z[k] + (new - edge[k, q]) / mu[k, q]
        return np.where(out == 0.0, zin, out)


def collide(E, d, w, pc, pp, rng):
    """One collision: returns the index array of survivors and new E, d, w."""
    u = rng.uniform(size=E.size)
    ic = np.where(u < pc)[0]
    ip = np.where((u >= pc) & (u < pc + pp))[0]
    ct = m.kn_sample_cos(E[ic], rng)
    En = E[ic] / (1.0 + E[ic] / ME_C2 * (1.0 - ct))
    dn = m._rotate(d[ic], ct, rng)
    idx = np.concatenate([ic, ip])
    return (idx, np.concatenate([En, np.full(ip.size, ME_C2)]),
            np.concatenate([dn, m._iso(ip.size, rng)]),
            np.concatenate([w[ic], 2.0 * w[ip]]))


def window(w, imp, rng):
    """Copies and the common new weight: n = floor(w I + u), weight 1/I."""
    n = np.floor(w * imp + rng.uniform(size=w.size)).astype(int)
    return np.repeat(np.arange(w.size), n), 1.0 / imp


def plane_wall(layers, E0, n_hist=200000, n_batch=10, seed=333, kappa=0.8, chunk=50000,
               response=m.air_kerma_response, e_edges=None, cos0=1.0):
    """Wide parallel beam at the angle arccos(cos0) to the normal.  Per incident
    photon: number and response (fluence, i.e. weight / |cos|) of the photons
    behind the wall that never collided (exact) and of those that did (sampled).
    B divides by the uncollided response exp(-X/cos0)/cos0, so its depth is the
    slant depth X/cos0.  B_energy leaves the 1/|cos| of the scattered photons
    out: energy alone, no slant (normal beam).  kappa = 0: analog."""
    W = Wall(layers, E0)
    rng = np.random.default_rng(seed)
    r0 = float(response(E0))
    per = n_hist // n_batch
    num, flu, res = np.zeros(n_batch), np.zeros(n_batch), np.zeros(n_batch)
    ren = np.zeros(n_batch)
    nc = np.zeros((n_batch, 12))
    e_edges = np.linspace(0.0, E0, 21) if e_edges is None else np.asarray(e_edges)
    spec = np.zeros((n_batch, e_edges.size - 1))
    cut = max(max(a.e_cut for a in W.media[-1:]), 0.021)
    flights = 0
    for b in range(n_batch):
        for c0 in range(0, per, chunk):
            n = min(chunk, per - c0)
            z, E, w = np.zeros(n), np.full(n, E0), np.ones(n)
            d = np.zeros((n, 3))
            d[:, 0], d[:, 2] = math.sqrt(1.0 - cos0 ** 2), cos0
            k = np.zeros(n, dtype=int)
            while E.size:
                flights += E.size
                z = W.fly(z, d[:, 2], E, rng)
                out = (z > W.T) & (k > 0)
                if out.any():
                    f = w[out] / np.maximum(d[out, 2], 1e-3)
                    num[b] += w[out].sum()
                    flu[b] += f.sum()
                    res[b] += (f * response(E[out])).sum()
                    ren[b] += (w[out] * response(E[out])).sum()
                    np.add.at(nc[b], np.minimum(k[out], 11), w[out])
                    spec[b] += np.histogram(E[out], e_edges, weights=w[out])[0]
                a = (z > 0.0) & (z < W.T)
                z, E, w, d, k = z[a], E[a], w[a], d[a], k[a]
                if E.size == 0:
                    break
                if kappa > 0.0:
                    imp = np.exp(kappa * W.depth(z))
                    i, wn = window(w, imp, rng)
                    z, E, w, d, k = z[i], E[i], wn[i], d[i], k[i]
                j, q = W.layer(z), np.arange(E.size)
                mt = W.mus(E)[j, q]
                i, E2, d2, w2 = collide(E, d, w, W.mus(E, "incoh")[j, q] / mt,
                                        W.mus(E, "pair")[j, q] / mt, rng)
                z, k, E, d, w = z[i], k[i] + 1, E2, d2, w2
                a = E > cut
                z, E, w, d, k = z[a], E[a], w[a], d[a], k[a]

    def ms(v):
        v = v / per
        return v.mean(axis=0), v.std(axis=0, ddof=1) / math.sqrt(n_batch)
    u = math.exp(-W.X / cos0) / cos0
    N, sN = ms(num)
    F, sF = ms(flu)
    R, sR = ms(res / r0)
    return {"X": W.X, "uncollided": u, "B_energy": 1.0 + ms(ren / r0)[0] / u, "number": N, "se_number": sN, "fluence": F, "se_fluence": sF,
            "response": R, "se_response": sR, "B": 1.0 + R / u, "se_B": sR / u,
            "by_collisions": ms(nc)[0], "spec": ms(spec)[0], "e_edges": e_edges, "flights": flights}


def point_through(layers, E0, z_front, z_det, n_hist=400000, n_batch=10, seed=334, kappa=0.6,
                  chunk=50000, response=m.air_kerma_response):
    """Point isotropic source at the origin, wall face at z_front, detector on
    the axis at z_det behind the wall (both in the open, air ignored).  Every
    collision sends w p_KN exp(-tau) / l^2 to the detector; no collision can
    happen at the detector, so the variance is finite.  Returns the buildup
    factor of this arrangement."""
    W = Wall(layers, E0)
    rng = np.random.default_rng(seed)
    r0 = float(response(E0))
    per = n_hist // n_batch
    s = np.zeros(n_batch)
    cut = max(max(a.e_cut for a in W.media[-1:]), 0.021)
    cmin = 0.0                                  # only the forward half can hit the wall

    def tau_out(z, c, E):
        """Optical path from depth z to the back face along cosine c > 0."""
        mu = W.mus(E)
        lo, hi = W.z[:-1, None], W.z[1:, None]
        return (mu * np.clip(hi - np.maximum(lo, z[None, :]), 0.0, None)).sum(axis=0) / c

    for b in range(n_batch):
        for c0 in range(0, per, chunk):
            n = min(chunk, per - c0)
            c = rng.uniform(cmin, 1.0, n)
            ph = rng.uniform(0, 2 * math.pi, n)
            sn = np.sqrt(1 - c * c)
            d = np.stack([sn * np.cos(ph), sn * np.sin(ph), c], axis=1)
            lat = d[:, :2] * (z_front / np.maximum(c, 1e-9))[:, None]
            z, E, w = np.zeros(n), np.full(n, E0), np.full(n, 0.5)
            while E.size:
                zn = W.fly(z, d[:, 2], E, rng)
                a = (zn > 0.0) & (zn < W.T)
                lat = lat[a] + d[a, :2] * ((zn[a] - z[a]) / d[a, 2])[:, None]
                z, E, w, d = zn[a], E[a], w[a], d[a]
                if E.size == 0:
                    break
                near = np.hypot(lat[:, 0], lat[:, 1]) < 20 * z_det
                lat, z, E, w, d = lat[near], z[near], E[near], w[near], d[near]
                imp = 2.0 * np.exp(kappa * W.depth(z))
                i, wn = window(w, imp, rng)
                lat, z, E, w, d = lat[i], z[i], E[i], wn[i], d[i]
                if E.size == 0:
                    break
                j, q = W.layer(z), np.arange(E.size)
                mt = W.mus(E)[j, q]
                pc, pp = W.mus(E, "incoh")[j, q] / mt, W.mus(E, "pair")[j, q] / mt
                v = np.stack([-lat[:, 0], -lat[:, 1], z_det - z_front - z], axis=1)
                ell = np.linalg.norm(v, axis=1)
                om = v / ell[:, None]
                ct = np.einsum("ij,ij->i", d, om)
                Ep = E / (1.0 + E / ME_C2 * (1.0 - ct))
                ok = Ep > 0.021
                g = np.zeros(E.size)
                g[ok] = (w * pc * m.kn_pdf_solid_angle(E, ct))[ok] / ell[ok] ** 2 \
                    * np.exp(-tau_out(z[ok], om[ok, 2], Ep[ok])) * response(Ep[ok])
                s[b] += g.sum()
                if pp.max() > 0.0:
                    e5 = np.full(E.size, ME_C2)
                    s[b] += (w * pp * 2.0 / (4 * math.pi) / ell ** 2
                             * np.exp(-tau_out(z, om[:, 2], e5)) * response(e5)).sum()
                i, E2, d2, w2 = collide(E, d, w, pc, pp, rng)
                z, lat, E, d, w = z[i], lat[i], E2, d2, w2
                a = E > cut
                z, lat, E, w, d = z[a], lat[a], E[a], w[a], d[a]
    unc = r0 * math.exp(-W.X) / (4 * math.pi * z_det ** 2)
    B = 1.0 + s / per / unc
    return {"X": W.X, "B": float(B.mean()), "se": float(B.std(ddof=1) / math.sqrt(n_batch))}


def decay_constant(c):
    """kappa (per mean free path) of the infinite one-speed medium with isotropic
    scattering ratio c:  (c / 2 kappa) ln((1 + kappa)/(1 - kappa)) = 1."""
    lo, hi = 1e-9, 1.0 - 1e-15
    for _ in range(200):
        k = 0.5 * (lo + hi)
        if c / (2 * k) * math.log((1 + k) / (1 - k)) < 1.0:
            lo = k
        else:
            hi = k
    return 0.5 * (lo + hi)


def slab_window(T, c, n_hist, kappa, seed=331, n_batch=10):
    """One-speed slab of lesson h-vr: implicit capture and the weight window
    I(x) = exp(kappa x).  Cost = flights, as in model_adv.slab_transmission."""
    rng = np.random.default_rng(seed)
    per = n_hist // n_batch
    vals, hits, flights = np.zeros(n_batch), 0, 0
    for b in range(n_batch):
        x, mu, w = np.zeros(per), np.sqrt(rng.uniform(size=per)), np.ones(per)
        while x.size:
            flights += x.size
            x = x - mu * np.log(rng.uniform(size=x.size))
            r = x >= T
            vals[b] += w[r].sum()
            hits += int(r.sum())
            a = (~r) & (x > 0.0)
            x, w = x[a], w[a] * c
            i, wn = window(w, np.exp(kappa * x), rng)
            x, w = x[i], wn[i]
            mu = rng.uniform(-1.0, 1.0, x.size)
    vals = vals / per
    mean, se = float(vals.mean()), float(vals.std(ddof=1) / math.sqrt(n_batch))
    fom = 1.0 / ((se / mean) ** 2 * flights / 1e6) if se > 0 and mean > 0 else 0.0
    return {"T": mean, "se": se, "hits": hits, "flights": flights, "fom": fom}
