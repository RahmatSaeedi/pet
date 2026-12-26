"""Chapter 33, advanced topics: wall albedo and ducts, skyshine, variance
reduction in a one-speed slab.  Built on model.py (same cross sections, same
Klein-Nishina sampling).  Teaching codes (see the chapter's tools section).
"""
from __future__ import annotations

import math
import time

import numpy as np

import model as m
from model import ME_C2, _iso, _rotate, kn_pdf_solid_angle, kn_sample_cos

# ---------------------------------------------------------------- wall albedo


def wall_albedo(med: m.Medium, E0: float, n_hist: int = 400000, n_cos: int = 10,
                seed: int = 7, response: str = "air_kerma", chunk: int = 100000):
    """Dose albedo of a semi-infinite wall for a normal beam.

    A photon enters the wall at z = 0 moving along +z.  Photons that come back
    out through z = 0 are binned by the polar cosine c = |u_z| to the outward
    normal.  The differential dose albedo is
        alpha(c) = [ sum of w * resp(E) of exits in the bin ]
                   / (N * resp(E0) * 2 pi * dc)            per steradian,
    i.e. the response leaving per steradian per unit incident response
    (azimuth averaged).  Also returns the total reflection coefficient
    (sum of w resp(E)) / (N resp(E0)) and the number-reflection coefficient.
    """
    rng = np.random.default_rng(seed)
    if response == "air_kerma":
        resp = m.air_kerma_response
    else:
        key = med.name
        resp = lambda E: np.asarray(E) * m.mu_en_rho(key, E)   # noqa: E731
    r0 = float(resp(E0))
    edges = np.linspace(0.0, 1.0, n_cos + 1)
    tally = np.zeros(n_cos)
    ntally = 0.0
    done = 0
    while done < n_hist:
        n = min(chunk, n_hist - done)
        done += n
        z = np.zeros(n)
        d = np.zeros((n, 3))
        d[:, 2] = 1.0
        E = np.full(n, E0)
        w = np.ones(n)
        while E.size:
            mut = med.mu(E)
            s = -np.log(rng.uniform(size=E.size)) / mut
            z = z + d[:, 2] * s
            out = z < 0.0
            if out.any():
                c = np.abs(d[out, 2])
                idx = np.minimum((c * n_cos).astype(int), n_cos - 1)
                np.add.at(tally, idx, w[out] * resp(E[out]))
                ntally += float(np.sum(w[out]))
            alive = ~out
            z, d, E, w, mut = z[alive], d[alive], E[alive], w[alive], mut[alive]
            if E.size == 0:
                break
            pc = med.mu(E, "incoh") / mut
            pp = med.mu(E, "pair") / mut
            u = rng.uniform(size=E.size)
            comp = u < pc
            pair = (~comp) & (u < pc + pp)
            ic = np.where(comp)[0]
            ct = kn_sample_cos(E[ic], rng)
            a = E[ic] / ME_C2
            En = E[ic] / (1.0 + a * (1.0 - ct))
            dn = _rotate(d[ic], ct, rng)
            ip = np.where(pair)[0]
            z = np.concatenate([z[ic], z[ip]])
            d = np.concatenate([dn, _iso(ip.size, rng)])
            En = np.concatenate([En, np.full(ip.size, ME_C2)])
            w = np.concatenate([w[ic], 2.0 * w[ip]])
            keep = En > max(med.e_cut, 0.021)
            z, d, E, w = z[keep], d[keep], En[keep], w[keep]
    dc = edges[1] - edges[0]
    alpha = tally / (n_hist * r0 * 2.0 * math.pi * dc)
    return {"cos_mid": 0.5 * (edges[1:] + edges[:-1]), "alpha_per_sr": alpha,
            "R_response": float(tally.sum() / (n_hist * r0)),
            "R_number": ntally / n_hist, "E0": E0, "medium": med.name}


def duct_one_bend(alpha: dict, s1: float, s2: float, d: float, S: float, resp0: float,
                  n: int = 40):
    """Dose from a source S (photons/s, isotropic) at the mouth of a square duct
    (side d) with one 90-degree bend.  Leg 1 has length s1 (source to the
    centre of the bend), leg 2 length s2 (centre of the bend to the detector on
    the axis of leg 2).  Single reflection from the end wall of leg 1 only:
        D = sum over wall patches of  Phi_in(patch) * alpha(cos theta_out) cos(th0)
            dA / l^2 * resp0,
    with normal incidence (cos th0 ~ 1 for the end wall) and the incident
    fluence of a point source Phi_in = S / (4 pi r1^2), r1 = distance source to
    patch.  Air attenuation and wall penetration are ignored.  Returns the
    detector response rate (resp0 units per second per cm^2 -> multiply by the
    caller's conversion) and the direct-line response for comparison.
    """
    # geometry (cm): source at x=0, end wall at x = s1 + d/2, spanning y,z in [-d/2, d/2];
    # detector at (s1, s2, 0) on the axis of leg 2.
    xw = s1 + d / 2.0
    ys = (np.arange(n) + 0.5) / n * d - d / 2.0
    zs = ys.copy()
    Y, Z = np.meshgrid(ys, zs, indexing="ij")
    dA = (d / n) ** 2
    r1sq = xw**2 + Y**2 + Z**2
    cos0 = xw / np.sqrt(r1sq)
    phi_in = S / (4.0 * math.pi * r1sq)
    vx, vy, vz = (s1 - xw) * np.ones_like(Y), s2 - Y, -Z
    ell = np.sqrt(vx**2 + vy**2 + vz**2)
    cos_out = np.abs(vx) / ell
    a = np.interp(cos_out, alpha["cos_mid"], alpha["alpha_per_sr"])
    contrib = phi_in * cos0 * a * dA / ell**2
    return float(contrib.sum() * resp0)


# ------------------------------------------------------------------ skyshine
def skyshine_nee(med: m.Medium, E0: float, d_list, n_hist: int = 200000, n_batch: int = 10,
                 seed: int = 44, r_kill_mfp: float = 12.0, max_coll: int = 10000, ground: bool = False):
    """Air-scattered fluence-response at ground detectors for a vertical beam.

    One photon per history leaves the origin along +z; the detector sits at
    (d, 0, 0).  Unbounded air (no ground, no building).  Next-event estimator:
    each collision site sends the Klein-Nishina probability toward the
    detector times the attenuation to it.  The uncollided beam never reaches
    the detector (it goes straight up), so every contribution is scattered.
    ground=True: a photon that crosses z = 0 is absorbed there.
    Returns response per source photon (air-kerma response, MeV cm^2/g per cm^2).
    """
    rng = np.random.default_rng(seed)
    d = np.array(d_list, dtype=float) * 100.0          # cm
    mu0 = float(med.mu(E0))
    per = n_hist // n_batch
    sums = np.zeros((n_batch, d.size))
    r_kill = d.max() + r_kill_mfp / mu0
    for b in range(n_batch):
        pos = np.zeros((per, 3))
        dr = np.zeros((per, 3))
        dr[:, 2] = 1.0
        E = np.full(per, E0)
        w = np.ones(per)
        ncoll = 0
        while E.size and ncoll < max_coll:
            ncoll += 1
            mut = med.mu(E)
            s = -np.log(rng.uniform(size=E.size)) / mut
            pos = pos + dr * s[:, None]
            alive = np.einsum("ij,ij->i", pos, pos) < r_kill**2
            if ground:
                alive &= pos[:, 2] > 0.0
            pos, dr, E, w, mut = pos[alive], dr[alive], E[alive], w[alive], mut[alive]
            if E.size == 0:
                break
            pc = med.mu(E, "incoh") / mut
            for j, dx in enumerate(d):
                v = np.array([dx, 0.0, 0.0]) - pos
                ell = np.linalg.norm(v, axis=1)
                om = v / ell[:, None]
                ct = np.einsum("ij,ij->i", dr, om)
                a = E / ME_C2
                Ep = E / (1.0 + a * (1.0 - ct))
                c = w * pc * kn_pdf_solid_angle(E, ct) * np.exp(-med.mu(Ep) * ell) / ell**2 \
                    * m.air_kerma_response(Ep)
                sums[b, j] += float(np.sum(c))
            u = rng.uniform(size=E.size)
            comp = u < pc
            ic = np.where(comp)[0]
            ct = kn_sample_cos(E[ic], rng)
            a = E[ic] / ME_C2
            En = E[ic] / (1.0 + a * (1.0 - ct))
            dn = _rotate(dr[ic], ct, rng)
            keep = En > max(med.e_cut, 0.021)
            pos, dr, E, w = pos[ic][keep], dn[keep], En[keep], w[ic][keep]
    est = sums / per
    return {"d_m": np.array(d_list, dtype=float), "resp": est.mean(axis=0),
            "se": est.std(axis=0, ddof=1) / math.sqrt(n_batch)}


def skyshine_single(med: m.Medium, E0: float, d_list, n: int = 20000, h_max_mfp: float = 40.0):
    """Single-scatter skyshine integral for the same geometry:
        resp(d) = integral_0^inf mu_c e^{-mu h} p_KN(Omega_h) e^{-mu(E') l} / l^2 resp(E') dh,
    l = sqrt(d^2 + h^2), cos(theta_s) = -h / l (beam along +z, detector at (d,0,0))."""
    mu0 = float(med.mu(E0))
    out = []
    for dm in d_list:
        dx = dm * 100.0
        h = (np.arange(n) + 0.5) / n * (h_max_mfp / mu0)
        dh = h_max_mfp / mu0 / n
        ell = np.sqrt(dx**2 + h**2)
        ct = -h / ell
        a = E0 / ME_C2
        Ep = E0 / (1.0 + a * (1.0 - ct))
        f = float(med.mu(E0, "incoh")) * np.exp(-mu0 * h) * kn_pdf_solid_angle(E0, ct) \
            * np.exp(-med.mu(Ep) * ell) / ell**2 * m.air_kerma_response(Ep)
        out.append(float(np.sum(f) * dh))
    return np.array(out)


# --------------------------------------------------- one-speed slab: variance
def slab_transmission(T: float, c: float, n_hist: int, seed: int = 331, method: str = "analog",
                      kappa: float | None = None, n_batch: int = 10, w_roulette: float = 0.25):
    """Transmission (partial current out of the right face over partial current
    into the left face) of a one-speed slab of T mean free paths with isotropic
    scattering ratio c, for an incoming isotropic angular flux on the left
    face (cosine-law entry), vacuum on the right.

    method: 'analog'        absorption kills the particle;
            'implicit'      survival biasing (weight x c at every collision, no
                            absorption) with Russian roulette below w_roulette;
            'split'         implicit capture + importance I(x) = exp(kappa x):
                            at each collision n = floor(I_new/I_old + u) copies,
                            each of weight w * I_old/I_new (splitting and
                            roulette in one unbiased rule).
    Returns dict(T, se, flights, fom (per million flights, deterministic),
    seconds and fom_time (machine-dependent), hits).
    """
    rng = np.random.default_rng(seed)
    per = n_hist // n_batch
    vals = np.zeros(n_batch)
    t0 = time.perf_counter()
    hits = 0
    flights = 0
    for b in range(n_batch):
        n = per
        x = np.zeros(n)
        mu = np.sqrt(rng.uniform(size=n))          # cosine-law entry: pdf 2 mu
        w = np.ones(n)
        imp = np.ones(n)
        score = 0.0
        while x.size:
            s = -np.log(rng.uniform(size=x.size))
            flights += int(x.size)
            x = x + mu * s
            right = x >= T
            if right.any():
                score += float(np.sum(w[right]))
                hits += int(right.sum())
            alive = (~right) & (x > 0.0)
            x, mu, w, imp = x[alive], mu[alive], w[alive], imp[alive]
            if x.size == 0:
                break
            if method == "analog":
                surv = rng.uniform(size=x.size) < c
                x, mu, w, imp = x[surv], mu[surv], w[surv], imp[surv]
            else:
                w = w * c
                if method == "split":
                    new = np.exp(kappa * x)
                    r = new / imp
                    k = np.floor(r + rng.uniform(size=x.size)).astype(int)
                    w = w / r
                    idx = np.repeat(np.arange(x.size), k)
                    x, mu, w, imp = x[idx], mu[idx], w[idx], new[idx]
                else:
                    low = w < w_roulette
                    surv = np.where(low, rng.uniform(size=x.size) < w / w_roulette, True)
                    w = np.where(low, w_roulette, w)
                    x, mu, w, imp = x[surv], mu[surv], w[surv], imp[surv]
            mu = rng.uniform(-1.0, 1.0, size=x.size)       # isotropic scattering
        vals[b] = score / per            # each history carries one unit of entering current
    t = vals
    sec = time.perf_counter() - t0
    mean, se = float(t.mean()), float(t.std(ddof=1) / math.sqrt(n_batch))
    rel2 = (se / mean) ** 2 if mean > 0 and se > 0 else 0.0
    # cost = flights tracked (one free flight to the next collision or face):
    # deterministic, so the figure of merit is reproducible; wall-clock seconds
    # are returned separately and are machine-dependent.
    fom = 1.0 / (rel2 * flights / 1.0e6) if rel2 > 0 else 0.0
    fom_time = 1.0 / (rel2 * sec) if rel2 > 0 else 0.0
    return {"T": mean, "se": se, "seconds": sec, "fom": fom, "fom_time": fom_time,
            "flights": flights, "hits": hits, "method": method}


def slab_transmission_sn(T: float, c: float, cells: int = 400, angles: int = 32):
    """Chapter 7's S_N slab program (companion/ch07/sn.py) for the same problem:
    its converged scalar flux gives the emission density, and one more
    characteristic sweep gives the angular flux leaving the right face."""
    from homayoun.chapters import load
    sn = load(7, "sn")
    sl = sn.Slab([(T, cells, {"st": 1.0, "ss": c})], angles)
    phi = sl.fixed_source(1.0)       # incoming isotropic psi_0 = 1 on the left face
    q = c * phi
    h, st = sl.h, sl.st
    j_out = 0.0
    for mu, w in zip(sl.mu, sl.w):
        tau = st * h / mu
        e = np.exp(-tau)
        psi = 1.0                                  # incoming isotropic psi_0 = 1
        for i in range(sl.n):
            qi = q[i] / 2.0
            psi = psi * e[i] + qi / st[i] * (1.0 - e[i])
        j_out += w * mu * psi
    return j_out / 0.5
