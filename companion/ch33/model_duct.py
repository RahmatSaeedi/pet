"""Chapter 33, lesson g-duct: a square duct with one right-angle bend, two ways.

  patch_ratio()       one reflection from each of the four wall patches that the
                      source lights AND the detector sees: the end wall of leg 1
                      (lit square on, seen at grazing exit), the wall facing
                      the mouth of leg 2 (lit at grazing incidence, seen face on),
                      the floor and the ceiling of the corner (grazing both ways);
  albedo_direction()  the response albedo for ONE exit direction;
  one_collision()     the integral over all the concrete of exactly one collision,
                      place by place (no sampling of tracks);
  bent_duct_mc()      photon transport in the concrete around the duct, so every
                      number of reflections and the way through the inner corner
                      are in it.

Coordinates (cm): source at the origin, on the axis at the open mouth of leg 1,
which runs along +x to the centre of the bend (L1, 0, 0); leg 2 runs along +y
to the detector (L1, L2, 0) at its open mouth.  Concrete fills x > 0, y < L2
outside the duct; what goes to x < 0 or y > L2 is lost.  Tracking: Woodcock
(virtual collisions in the air of the duct); air itself is ignored.
"""
from __future__ import annotations

import math

import numpy as np

import model as m
from model import ME_C2
from model_layers import collide


def wall_reflection(med, E0, cos0, lo, hi, n_hist=2000000, n_batch=10, seed=71, chunk=200000):
    """Response albedo of a thick wall for a beam arriving at cosine cos0,
    averaged over exit cosines lo..hi and over azimuth (per steradian), and the
    whole returned response, per unit incident response."""
    rng = np.random.default_rng(seed)
    r0 = float(m.air_kerma_response(E0))
    per = n_hist // n_batch
    a, tot = np.zeros(n_batch), np.zeros(n_batch)
    for b in range(n_batch):
        for c0 in range(0, per, chunk):
            n = min(chunk, per - c0)
            z, E, w = np.zeros(n), np.full(n, E0), np.ones(n)
            d = np.tile([math.sqrt(1 - cos0 ** 2), 0.0, cos0], (n, 1))
            while E.size:
                mt = med.mu(E)
                z = z - d[:, 2] * np.log(rng.uniform(size=E.size)) / mt
                o = z < 0.0
                v = w[o] * m.air_kerma_response(E[o])
                c = -d[o, 2]
                a[b] += v[(c >= lo) & (c < hi)].sum()
                tot[b] += v.sum()
                q = ~o
                z, E, w, d, mt = z[q], E[q], w[q], d[q], mt[q]
                if E.size == 0:
                    break
                i, E, d, w = collide(E, d, w, med.mu(E, "incoh") / mt, med.mu(E, "pair") / mt, rng)
                z = z[i]
                q = E > 0.021
                z, E, w, d = z[q], E[q], w[q], d[q]
    a = a / (per * r0 * 2 * math.pi * (hi - lo))
    tot = tot / (per * r0)
    s = 1.0 / math.sqrt(n_batch)
    return {"alpha": a.mean(), "se": a.std(ddof=1) * s, "total": tot.mean(), "se_total": tot.std(ddof=1) * s}


def albedo_direction(med, E0, cos0, cos_out, phi, n_hist=400000, n_batch=10, seed=73, chunk=100000):
    """Response albedo per steradian for the exit direction (cos_out, phi): every
    collision in the wall sends its expected share that way.  phi is the angle
    between the horizontal parts of the incident and of the exit direction."""
    rng = np.random.default_rng(seed)
    r0 = float(m.air_kerma_response(E0))
    so = math.sqrt(1.0 - cos_out ** 2)
    out = np.array([so * math.cos(phi), so * math.sin(phi), -cos_out])
    per = n_hist // n_batch
    a, one = np.zeros(n_batch), np.zeros(n_batch)
    for b in range(n_batch):
        for c0 in range(0, per, chunk):
            n = min(chunk, per - c0)
            z, E, w = np.zeros(n), np.full(n, E0), np.ones(n)
            d = np.tile([math.sqrt(1 - cos0 ** 2), 0.0, cos0], (n, 1))
            first = True
            while E.size:
                mt = med.mu(E)
                z = z - d[:, 2] * np.log(rng.uniform(size=E.size)) / mt
                q = z > 0.0
                z, E, w, d, mt = z[q], E[q], w[q], d[q], mt[q]
                if E.size == 0:
                    break
                pc, pp = med.mu(E, "incoh") / mt, med.mu(E, "pair") / mt
                ct = d @ out
                Ep = np.maximum(E / (1 + E / ME_C2 * (1 - ct)), 0.0205)
                s = (w * pc * m.kn_pdf_solid_angle(E, ct) * np.exp(-med.mu(Ep) * z / cos_out)
                     * m.air_kerma_response(Ep)).sum()
                a[b] += s
                if first:
                    one[b] += s
                    first = False
                i, E, d, w = collide(E, d, w, pc, pp, rng)
                z = z[i]
                q = E > 0.021
                z, E, w, d = z[q], E[q], w[q], d[q]
    a, one = a / (per * r0), one / (per * r0)
    return {"alpha": a.mean(), "se": a.std(ddof=1) / math.sqrt(n_batch), "one": one.mean()}


def patch_ratio(alpha, L1, L2, h, wall, n=60):
    """Reflected over open-air response (distance sqrt(L1^2 + L2^2)) of one lit
    patch of side h: wall 'end' (x = L1 + h/2), 'facing' (y = -h/2) or 'floor'
    (z = -h/2, the part of the floor under the corner)."""
    u = (np.arange(n) + 0.5) / n * h - h / 2
    U, Z = np.meshgrid(u, u, indexing="ij")
    if wall == "end":
        X, Y = np.full_like(U, L1 + h / 2), U
        nx, ny, nz = -1.0, 0.0, 0.0
    elif wall == "facing":
        X, Y = L1 + U, np.full_like(U, -h / 2)
        nx, ny, nz = 0.0, 1.0, 0.0
    else:
        X, Y, Z = L1 + U, Z, np.full_like(U, -h / 2)
        nx, ny, nz = 0.0, 0.0, 1.0
    r2 = X ** 2 + Y ** 2 + Z ** 2
    cin = np.abs(X * nx + Y * ny + Z * nz) / np.sqrt(r2)
    ell2 = (L1 - X) ** 2 + (L2 - Y) ** 2 + Z ** 2
    return float(((L1 ** 2 + L2 ** 2) / r2 * cin * alpha / ell2).sum() * (h / n) ** 2)


def _void_length(p, u, s, boxes):
    """Length inside the duct of the segments p + t u, 0 <= t <= s."""
    tot = np.zeros(s.size)
    with np.errstate(divide="ignore", invalid="ignore"):
        for lo, hi in boxes:
            a, b = (lo - p) / u, (hi - p) / u
            t0 = np.maximum(np.nanmax(np.minimum(a, b), axis=1), 0.0)
            t1 = np.minimum(np.nanmin(np.maximum(a, b), axis=1), s)
            tot += np.maximum(t1 - t0, 0.0)
    return tot


PLACES = ["end", "facing", "floor", "corner", "leg1", "leg2"]


def place_of(p, L1, g):
    """Where in the concrete a collision is: 0 behind the end wall, 1 behind the
    facing wall, 2 under the floor or above the ceiling of the corner, 3 the
    inner corner, 4 around leg 1, 5 around leg 2."""
    x, y, z = p[:, 0], p[:, 1], p[:, 2]
    out = np.where(y > g, np.where(x < L1 - g, 3, 5), 4)
    out = np.where((x > L1 + g) & (y < g), 0, out)
    out = np.where((y < -g) & (x > L1 - g) & (x <= L1 + g), 1, out)
    return np.where((np.abs(z) > g) & (np.abs(x - L1) <= g) & (np.abs(y) <= g), 2, out)


def one_collision(med, E0, L1, L2, h, n=2 ** 17, seed=5):
    """Exactly one collision anywhere in the concrete, as an integral over its
    place: 1/(4 pi r^2) exp(-tau in) mu_c p_KN exp(-tau out) / l^2, over the
    open-air response.  The concrete is cut into 25 blocks around the two legs;
    each block is integrated with n quasi-random (Sobol) points, exponential in
    the depth behind a face.  Returns the share of every place."""
    from scipy.stats import qmc
    g = h / 2
    boxes = [(np.array([0.0, -g, -g]), np.array([L1 + g, g, g])),
             (np.array([L1 - g, g, -g]), np.array([L1 + g, L2, g]))]
    det = np.array([L1, L2, 0.0])
    r0 = float(m.air_kerma_response(E0))
    free = r0 / (4 * math.pi * (L1 ** 2 + L2 ** 2))
    muc, mu0 = float(med.mu(E0, "incoh")), float(med.mu(E0))
    tot = np.zeros(6)

    def axis(u, a, b, side, scale):
        """Points in (a, b) and their inverse density; side 0 uniform, -1/+1
        exponential away from b / from a."""
        if side == 0:
            return a + u * (b - a), np.full(u.size, b - a)
        k = 1.0 - math.exp(-(b - a) / scale)
        s = -scale * np.log1p(-u * k)
        w = scale * k * np.exp(s / scale)
        return (b - s, w) if side < 0 else (a + s, w)
    xb = [(0.0, L1 - g, -1, 40.0), (L1 - g, L1 + g, 0, 0), (L1 + g, L1 + 80, 1, 4.0)]
    yb = [(-80.0, -g, -1, 4.0), (-g, g, 0, 0), (g, L2, 1, 40.0)]
    zb = [(-80.0, -g, -1, 4.0), (-g, g, 0, 0), (g, 80.0, 1, 4.0)]
    for i, bx in enumerate(xb):
        for j, by in enumerate(yb):
            for k, bz in enumerate(zb):
                if k == 1 and ((j == 1 and i < 2) or (i == 1 and j == 2)):
                    continue                                    # the open duct
                U = qmc.Sobol(3, seed=seed).random(n)
                bx_, by_ = bx, by
                if i == 0 and j == 2:                           # inner corner: thin in both
                    bx_, by_ = (bx[0], bx[1], -1, 5.0), (by[0], by[1], 1, 5.0)
                X, wx = axis(U[:, 0], *bx_)
                Y, wy = axis(U[:, 1], *by_)
                Z, wz = axis(U[:, 2], *bz)
                p = np.stack([X, Y, Z], axis=1)
                r = np.linalg.norm(p, axis=1)
                uin = p / r[:, None]
                v = det - p
                ell = np.linalg.norm(v, axis=1)
                om = v / ell[:, None]
                ct = np.einsum("ij,ij->i", uin, om)
                Ep = np.maximum(E0 / (1 + E0 / ME_C2 * (1 - ct)), 0.0205)
                t1 = mu0 * (r - _void_length(np.zeros_like(p) + 1e-9, uin, r, boxes))
                t2 = med.mu(Ep) * (ell - _void_length(p, om, ell, boxes))
                f = np.exp(-t1 - t2) / (4 * math.pi * r ** 2) * muc \
                    * m.kn_pdf_solid_angle(np.full(n, E0), ct) / ell ** 2 * m.air_kerma_response(Ep) / free
                np.add.at(tot, place_of(p, L1, g), f * wx * wy * wz / n)
    return dict(zip(PLACES, tot))


def bent_duct_mc(med, E0, L1, L2, h, n_hist=1000000, n_batch=10, seed=72, chunk=100000):
    """Response at the detector over the open-air response at the same straight
    distance, split by the place of the last collision."""
    g = h / 2
    boxes = [(np.array([0.0, -g, -g]), np.array([L1 + g, g, g])),
             (np.array([L1 - g, g, -g]), np.array([L1 + g, L2, g]))]
    det = np.array([L1, L2, 0.0])
    rng = np.random.default_rng(seed)
    free = float(m.air_kerma_response(E0)) / (4 * math.pi * (L1 ** 2 + L2 ** 2))
    per = n_hist // n_batch
    T, F1 = np.zeros((n_batch, 6)), np.zeros((n_batch, 6))
    c1 = L1 / math.hypot(L1, 3 * h)
    for b in range(n_batch):
        for c0 in range(0, per, chunk):
            n = min(chunk, per - c0)
            pick = rng.uniform(size=n) < 0.25
            c = np.where(pick, rng.uniform(0, 1, n), rng.uniform(c1, 1, n))
            pdf = 0.25 + 0.75 * (c > c1) / (1 - c1)          # per unit cosine on (0, 1)
            w = 0.5 / pdf
            ph = rng.uniform(0, 2 * math.pi, n)
            sn = np.sqrt(1 - c * c)
            d = np.stack([c, sn * np.cos(ph), sn * np.sin(ph)], axis=1)
            p, E, k = np.zeros((n, 3)), np.full(n, E0), np.zeros(n, dtype=int)
            while E.size:
                mt = med.mu(E)
                p = p - d * (np.log(rng.uniform(size=E.size)) / mt)[:, None]
                a = (p[:, 0] > 0) & (p[:, 1] < L2) & (p[:, 0] < L1 + 80) & (p[:, 1] > -80) \
                    & (np.abs(p[:, 2]) < 80)
                p, E, w, d, k, mt = p[a], E[a], w[a], d[a], k[a], mt[a]
                if E.size == 0:
                    break
                void = np.zeros(E.size, dtype=bool)
                for lo, hi in boxes:
                    void |= ((p > lo) & (p < hi)).all(axis=1)
                r = np.where(~void)[0]
                pc, pp = med.mu(E[r], "incoh") / mt[r], med.mu(E[r], "pair") / mt[r]
                v = det - p[r]
                ell = np.linalg.norm(v, axis=1)
                om = v / ell[:, None]
                ct = np.einsum("ij,ij->i", d[r], om)
                Ep = np.maximum(E[r] / (1 + E[r] / ME_C2 * (1 - ct)), 0.0205)
                tau = med.mu(Ep) * (ell - _void_length(p[r], om, ell, boxes))
                s = w[r] * pc * m.kn_pdf_solid_angle(E[r], ct) * np.exp(-tau) / ell ** 2 \
                    * m.air_kerma_response(Ep) / free
                place = place_of(p[r], L1, g)
                np.add.at(T[b], place, s)
                np.add.at(F1[b], place[k[r] == 0], s[k[r] == 0])
                i, E2, d2, w2 = collide(E[r], d[r], w[r], pc, pp, rng)
                q = np.where(void)[0]
                p = np.concatenate([p[r][i], p[q]])
                k = np.concatenate([k[r][i] + 1, k[q]])
                E, d, w = np.concatenate([E2, E[q]]), np.concatenate([d2, d[q]]), np.concatenate([w2, w[q]])
                a = E > 0.021
                p, E, w, d, k = p[a], E[a], w[a], d[a], k[a]
    T, F1 = T / per, F1 / per
    s = 1 / math.sqrt(n_batch)
    return {"ratio": T.sum(axis=1).mean(), "se": T.sum(axis=1).std(ddof=1) * s,
            "by_place": dict(zip(PLACES, T.mean(axis=0))), "se_place": dict(zip(PLACES, T.std(axis=0, ddof=1) * s)),
            "first": F1.sum(axis=1).mean(), "first_by_place": dict(zip(PLACES, F1.mean(axis=0)))}
