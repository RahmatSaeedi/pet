"""Chapter 33 extension (lesson g4): straight void channels in a photon wall.

Own module (model.py is not edited).  Analytic mean transmission of a wall
with a straight channel, and a periodic-slit slab Monte Carlo that uses the
book's Medium, Klein-Nishina sampler and air-kerma response.  Physics list of
the book: Klein-Nishina Compton, photoelectric absorbed on the spot, pair
production re-born as one 0.511 MeV photon of weight 2; no coherent
scattering, fluorescence or bremsstrahlung.
"""
from __future__ import annotations

import math

import numpy as np

import model as m


def mean_t_channel(mu: float, t: float, f: float) -> float:
    """Normal channel, beam along the channel: (1-f) exp(-mu t) + f."""
    return (1.0 - f) * math.exp(-mu * t) + f


def crossover_t(mu: float, f: float) -> float:
    """Thickness where the void term f equals the solid term (1-f)e^-mut."""
    return math.log((1.0 - f) / f) / mu


def slit_mean_t(mu: float, t: float, w: float, pitch: float,
                theta: float) -> dict:
    """Uncollided mean transmission of a wall of thickness t with a periodic
    slit (width w, axis normal to the wall, pitch `pitch`) for a parallel beam
    at angle theta (rad) from the normal.  A ray with entry offset v0 spends
    the length du(v0) of its normal advance inside the slit strip; its solid
    path is (t - du)/cos(theta).  du(v0) is a trapezoid: closed-form mean.
    Returns the mean, the fully open fraction and the solid reference."""
    c = math.cos(theta)
    a = mu / c
    t_ref = math.exp(-a * t)
    if theta == 0.0:
        f = w / pitch
        return {"mean": (1.0 - f) * math.exp(-mu * t) + f, "open": f,
                "solid": t_ref, "du_max": t}
    tn = math.tan(theta)
    du_max = min(t, w / tn)
    ramp_w = du_max * tn                     # width of each sloping side (cm)
    plat_w = (w + t * tn) - 2.0 * ramp_w     # width of the flat top (cm)
    ramp = tn * ((math.exp(a * du_max) - 1.0) / a - du_max)
    excess = 2.0 * ramp + plat_w * (math.exp(a * du_max) - 1.0)
    mean = t_ref * (1.0 + excess / pitch)
    open_frac = max(0.0, w - t * tn) / pitch
    return {"mean": mean, "open": open_frac, "solid": t_ref, "du_max": du_max}


def slit_mc(med: m.Medium, E0: float, t: float, w: float, pitch: float,
            theta: float, n_hist: int, seed: int = 331, n_batch: int = 10,
            chunk: int = 200000) -> dict:
    """Slab with a periodic slit (width w, pitch `pitch`, infinite along y),
    parallel source at angle theta from the normal over the whole pitch.
    Region tracking (void: no collisions; solid: exponential flights).
    Tally: air-kerma response / |cos| of every photon leaving the back face,
    relative to the unshielded response, split by whether the photon was born
    over the slit mouth (start) or over solid.  Backward exits are lost.
    Returns mean T (all), T born over slit, T born over solid, batch se."""
    rng = np.random.default_rng(seed)
    r0 = float(m.air_kerma_response(E0))
    half = 0.5 * w
    per = n_hist // n_batch
    tall = np.zeros(n_batch)
    tvoid = np.zeros(n_batch)
    for b in range(n_batch):
        for c0 in range(0, per, chunk):
            n = min(chunk, per - c0)
            x = rng.uniform(-0.5 * pitch, 0.5 * pitch, n)
            born_void = np.abs(x) < half
            z = np.zeros(n)
            d = np.zeros((n, 3))
            d[:, 0], d[:, 2] = math.sin(theta), math.cos(theta)
            E = np.full(n, E0)
            wt = np.ones(n)
            idx = np.arange(n)
            while idx.size:
                xp = x[idx] - pitch * np.round(x[idx] / pitch)
                ux, uz = d[idx, 0], d[idx, 2]
                invoid = np.abs(xp) < half
                # next slit-wall x in the travel direction (wrapped frame)
                up = np.where(xp < -half, -half, pitch - half)
                dn = np.where(xp > half, half, -pitch + half)
                xb = np.where(invoid, np.where(ux > 0, half, -half),
                              np.where(ux > 0, up, dn))
                with np.errstate(divide="ignore", invalid="ignore"):
                    sx = np.where(np.abs(ux) > 1e-12, (xb - xp) / ux, np.inf)
                    zb = np.where(uz > 0, t, 0.0)
                    sz = np.where(np.abs(uz) > 1e-12,
                                  (zb - z[idx]) / uz, np.inf)
                sb = np.minimum(sx, sz)
                mut = med.mu(E[idx])
                sc = -np.log(rng.uniform(size=idx.size))
                sc = sc / np.maximum(mut, 1e-300)
                sc = np.where(invoid, np.inf, sc)
                coll = sc < sb
                s = np.where(coll, sc, sb)
                x[idx] = x[idx] + ux * s
                z[idx] = z[idx] + uz * s
                hit_z = (~coll) & (sz <= sx)
                # step a hair past a slit wall so the next region is right
                x[idx] += np.where((~coll) & (~hit_z), 1e-7 * np.sign(ux), 0.0)
                # exits: forward face tallies, back face loses the photon
                out_f = hit_z & (z[idx] >= t - 1e-9)
                if out_f.any():
                    ii = idx[out_f]
                    val = wt[ii] * np.asarray(m.air_kerma_response(E[ii])) \
                        / np.maximum(np.abs(d[ii, 2]), 1e-6)
                    tall[b] += float(val.sum())
                    tvoid[b] += float(val[born_void[ii]].sum())
                gone = hit_z                  # a z boundary ends the history
                # collisions
                ic_loc = np.where(coll)[0]
                keep = ~gone
                keep_idx = idx[keep & ~coll]       # wall crossings: continue
                ic = idx[ic_loc]
                if ic.size:
                    mt = med.mu(E[ic])
                    pc = med.mu(E[ic], "incoh") / mt
                    pp = med.mu(E[ic], "pair") / mt
                    u = rng.uniform(size=ic.size)
                    comp = u < pc
                    pair = (~comp) & (u < pc + pp)
                    ik = ic[comp]
                    ct = m.kn_sample_cos(E[ik], rng)
                    a = E[ik] / m.ME_C2
                    E[ik] = E[ik] / (1.0 + a * (1.0 - ct))
                    d[ik] = m._rotate(d[ik], ct, rng)
                    ip = ic[pair]
                    E[ip] = m.ME_C2
                    wt[ip] *= 2.0
                    d[ip] = m._iso(ip.size, rng)
                    alive = ic[(comp | pair) & (E[ic] > max(med.e_cut, 0.021))]
                    keep_idx = np.concatenate([keep_idx, alive])
                idx = keep_idx
    norm = per * r0 * 1.0
    # all tallies are per source photon over the pitch; relative to unshielded
    return {"T": tall / norm, "T_void": tvoid / norm, "n_hist": n_hist,
            "mean": float(np.mean(tall / norm)),
            "se": float(np.std(tall / norm, ddof=1) / math.sqrt(n_batch)),
            "mean_void": float(np.mean(tvoid / norm)),
            "se_void": float(np.std(tvoid / norm, ddof=1)
                             / math.sqrt(n_batch))}
