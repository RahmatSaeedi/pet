"""Fast neutrons in the trap water: a small slowing-down Monte Carlo for
Chapter 23, lesson sec-ch23-d-neutron. It answers one question: how much of
the heating of water by fast neutrons, which is large between the plates, is
left at the centre of the trap?

Physics: elastic scattering only, isotropic in the centre-of-mass system, on
H-1 and O-16 (ENDF/B-VIII.0 group averages of Chapter 8), Al (2.2 b) and U
(7 b) with fixed teaching cross sections; smeared fuel cells; neutrons are
born with the fission spectrum on the fission map of Chapter 15 and followed
down to 10 keV (what is left below is under one percent of the energy).
Left out: inelastic scattering and the forward peak of elastic scattering on
heavy nuclei (both small beside hydrogen).

    python companion/ch23/neutron_mc.py      # writes data/neutron_mc.json
"""
import json
import math
import multiprocessing as mp
import os

import numpy as np

import photon_mc as pm

OUT = os.path.join(pm.HERE, "data", "neutron_mc.json")
AWR = np.array([0.99917, 15.858, 26.75, 236.0])
SAL, SU = 2.2, 7.0


def _data():
    from common import data
    n = data.nuclear()
    g = n["endf_ch08"]
    b = np.array([float(x) for x in g["group_bounds_eV"]])
    h = np.array([float(x) for x in g["nuclides"]["H-1"]["elastic_b"]])
    o = np.array([float(x) for x in g["nuclides"]["O-16"]["elastic_b"]])
    p = n["neutron_xs"]["fission"]["U-235"]["pfns_thermal"]
    e = np.array([float(x) for x in p["E_eV"]])
    c = np.array([float(x) for x in p["chi_per_eV"]])
    f = np.linspace(1e3, 1.5e7, 60000)
    y = np.interp(f, e, c)
    cdf = np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]))])
    return b, h, o, f, cdf / cdf[-1]


def run(a):
    n, seed = a
    rng = np.random.default_rng(seed)
    bnd, sh, so, fe, fc = _data()
    geo = pm.Geometry("smeared")
    na = 0.602214
    dens = {}
    for i, (_, parts) in enumerate(pm.materials(None, 1.0)):
        dens[i] = [parts.get("H", 0) / 1.008 * na, parts.get("O", 0) / 15.999 * na,
                   parts.get("Al", 0) / 26.98 * na + parts.get("C", 0) / 12.011 * na * 4.0 / SAL,
                   parts.get("U", 0) / 238.0 * na]
    nd = np.array([dens[i] for i in range(9)])
    xe, ye, q = pm.fission_map()
    c = np.concatenate([[0], np.cumsum(q.ravel())])
    c /= c[-1]
    k = np.clip(np.searchsorted(c, rng.random(n), side="right") - 1, 0, q.size - 1)
    iy, ix = np.divmod(k, q.shape[1])
    s = math.sin(math.pi * pm.H / 2 / pm.HEXT)
    p = np.column_stack([xe[ix] + rng.random(n) * (xe[ix + 1] - xe[ix]), ye[iy] + rng.random(n) * (ye[iy + 1] - ye[iy]),
                         pm.HEXT / math.pi * np.arcsin(s * (2 * rng.random(n) - 1))])
    e = np.interp(rng.random(n), fc, fe)
    d = pm._iso(n, rng)
    trap = np.zeros(len(bnd) - 1)               # track length by energy, r < 0.9, |z| < 10
    wat = np.zeros(2)                           # energy given to H and O: smeared cells, trap
    heat_cells = np.zeros(2)                    # energy to water and to the rest in the cells
    e_born = e.sum()
    present = [pm.WATER, pm.CELL_S, pm.CELL_C, pm.GRAPH]
    while len(e):
        g = np.clip(np.searchsorted(bnd, e, side="right") - 1, 0, len(sh) - 1)
        sig = np.stack([sh[g], so[g], np.full(len(e), SAL), np.full(len(e), SU)], 1)
        tot = {m: sig @ nd[m] for m in present}
        maj = np.max([tot[m] for m in present], axis=0)
        st = -np.log(1 - rng.random(len(e))) / maj
        _track_len(p, d, st, g, trap)
        p = p + d * st[:, None]
        ok = (np.abs(p) < 80.0).all(1)
        p, d, e, g, sig, maj = p[ok], d[ok], e[ok], g[ok], sig[ok], maj[ok]
        if not len(e):
            break
        m = geo.material(p)
        xs = sig * nd[m]
        x = xs.sum(1)
        r = np.flatnonzero(rng.random(len(e)) * maj < x)
        cum = np.cumsum(xs[r], 1)
        u = rng.random(len(r)) * cum[:, -1]
        nu = (u[:, None] > cum).sum(1)
        A = np.where((m[r] == pm.GRAPH) & (nu == 2), 11.898, AWR[nu])
        mu = 2 * rng.random(len(r)) - 1
        e1 = e[r] * (A * A + 2 * A * mu + 1) / (A + 1) ** 2
        ml = (1 + A * mu) / np.sqrt(A * A + 2 * A * mu + 1)
        de = e[r] - e1
        incell = (m[r] == pm.CELL_S) | (m[r] == pm.CELL_C)
        light = nu < 2
        heat_cells += [de[incell & light].sum(), de[incell & ~light].sum()]
        d[r] = pm._rotate(d[r], ml, rng)
        e[r] = e1
        k = e > 1e4
        p, d, e = p[k], d[k], e[k]
    return trap / n, heat_cells / n, e_born / n


def _track_len(p, d, s, g, out, rt=0.9, zt=10.0):
    a = d[:, 0] ** 2 + d[:, 1] ** 2 + 1e-30
    b = p[:, 0] * d[:, 0] + p[:, 1] * d[:, 1]
    disc = b * b - a * (p[:, 0] ** 2 + p[:, 1] ** 2 - rt * rt)
    h = np.flatnonzero(disc > 0)
    sq = np.sqrt(disc[h])
    t0 = np.maximum((-b[h] - sq) / a[h], 0)
    t1 = np.minimum((-b[h] + sq) / a[h], s[h])
    dz = np.where(np.abs(d[h, 2]) < 1e-12, 1e-12, d[h, 2])
    za, zb = (-zt - p[h, 2]) / dz, (zt - p[h, 2]) / dz
    ln = np.minimum(t1, np.maximum(za, zb)) - np.maximum(t0, np.minimum(za, zb))
    k = ln > 0
    np.add.at(out, g[h[k]], ln[k])


def main() -> None:
    from common import data  # noqa: F401  (fail early if the data are missing)
    pm.fission_map()
    with mp.Pool(min(16, os.cpu_count() or 4)) as pool:
        r = pool.map(run, [(100000, [2023, 99, b]) for b in range(160)], chunksize=1)
    t = np.array([x[0] for x in r])
    h = np.array([x[1] for x in r])
    json.dump({"n": len(r) * 100000, "bounds_eV": _data()[0].tolist(), "trap_track_cm": t.mean(0).tolist(),
               "trap_batches": t.reshape(10, -1, t.shape[1]).mean(1).tolist(),
               "cells_water_eV": h.mean(0)[0], "cells_rest_eV": h.mean(0)[1],
               "born_eV": float(np.mean([x[2] for x in r]))}, open(OUT, "w"))
    print("born", np.mean([x[2] for x in r]) / 1e6, "water in cells", h.mean(0) / 1e6, "trap track", t.mean(0).sum())


if __name__ == "__main__":
    main()
