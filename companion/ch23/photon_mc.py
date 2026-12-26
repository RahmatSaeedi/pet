"""Photon Monte Carlo of Chapter 23: the test of the chapter's straight-line
kernel (eq-ch23-kernel, eq-ch23-G) and of its three-group photon spectrum.

Physics: Compton scattering on free electrons (Klein-Nishina angles, NIST XCOM
incoherent cross section), photoelectric absorption with K fluorescence of U,
Lu and Te, pair production with two 0.511 MeV photons. Coherent scattering is
left out (it changes directions a little and gives no energy). Electrons give
their energy where they are born. Delta (Woodcock) tracking in the real
geometry: the benchmark map of Chapter 11, plates drawn one by one or
homogenised, the trap full of water with or without the teaching capsule.

Source of each history: one unit of photon ENERGY, so every tally is "per
photon energy born in the core". The place of birth follows the fission map of
Chapter 15 (companion/ch15/cores.py), the axial shape is the cosine of the
chapter (A-443). Energies: prompt fission photons of ENDF/B-VIII.0,
delayed fission photons exp(-1.1 E), capture photons of U like the prompt ones
but cut at the separation energy, H-1 2.223 MeV, Al lines.

This is a long run (minutes on many cores); its result is a kept file:

    python companion/ch23/photon_mc.py            # all cases, writes data/photon_mc.json
    python companion/ch23/photon_mc.py --quick    # a small run on the screen only

l_photon_mc.py reads the kept file and prints the tables of the chapter.
"""
from __future__ import annotations

import functools
import json
import math
import multiprocessing as mp
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
NRING = 10
OUT = os.path.join(HERE, "data", "photon_mc.json")
MEC2 = 0.51099895
E_CUT = 0.030                 # MeV; below it the photon gives its energy on the spot
NE = 700
EG = np.geomspace(0.0100001, 10.49, NE)
LEG = np.log(EG)
DLE = LEG[1] - LEG[0]
SPEC_EDGES = np.geomspace(0.030, 10.5, 81)
PX, PY, H, HEXT = 8.1, 7.7, 60.0, 76.0

# K fluorescence: edge (MeV), K share of the photoelectric effect above the
# edge, fluorescence yield, mean K photon energy (MeV); rounded handbook values
KFL = {"U": (0.11561, 0.77, 0.97, 0.100), "Lu": (0.06331, 0.82, 0.95, 0.055),
       "Te": (0.03181, 0.84, 0.875, 0.0277)}


def _tables():
    from common import data
    n = data.nuclear()
    el = {}
    for s in ("H", "C", "O", "Al"):
        el[s] = np.array(n["shielding_xs"]["elements"][s]["rows"], float)
    for s in ("Cu", "Mo", "Te", "Lu", "U"):
        el[s] = np.array(n["data_ch23"]["photon_partial"][s], float)
    out = {}
    for s, t in el.items():
        t = t[np.argsort(t[:, 0], kind="stable")].copy()
        for i in range(1, len(t)):                  # edges: two rows at one energy
            if t[i, 0] <= t[i - 1, 0]:
                t[i, 0] = t[i - 1, 0] * (1 + 1e-7)
        e = np.log(t[:, 0])
        pe = np.exp(np.interp(LEG, e, np.log(t[:, 3])))
        inc = np.exp(np.interp(LEG, e, np.log(t[:, 2])))
        pp = np.interp(LEG, e, t[:, 4] + t[:, 5])
        out[s] = (inc, pe, pp)
    return out


class Mats:
    """Macroscopic cross sections (1/cm) of the materials, one row each."""

    def __init__(self, comps: list[tuple[str, dict]]):
        t = _tables()
        self.names = [c[0] for c in comps]
        m = len(comps)
        self.tot, self.inc, self.pe = np.zeros((m, NE)), np.zeros((m, NE)), np.zeros((m, NE))
        self.pk, self.ek = np.zeros((m, NE)), np.zeros(m)
        self.rho = np.zeros(m)
        for i, (_, parts) in enumerate(comps):
            pp = np.zeros(NE)
            for s, d in parts.items():
                inc, pe, p = t[s]
                self.inc[i] += d * inc
                self.pe[i] += d * pe
                pp += d * p
                self.rho[i] += d
            self.tot[i] = self.inc[i] + self.pe[i] + pp
            for s, (edge, frac, yld, ek) in KFL.items():
                if s in parts:
                    self.pk[i] = np.where(EG > edge, frac * yld, 0.0) * parts[s] * t[s][1] / self.pe[i]
                    self.ek[i] = ek
        # mean energy given to electrons per collision, as a coefficient (1/cm)
        mean_t = np.array([_kn_mean_transfer(e) for e in EG])
        with np.errstate(invalid="ignore"):
            self.dep = (self.inc * mean_t + self.pe * (1 - self.pk * self.ek[:, None] / EG)
                        + (self.tot - self.inc - self.pe) * np.clip(1 - 2 * MEC2 / EG, 0, None))


_MU = np.linspace(-1, 1, 801)


def _kn_pdf(e):
    k = e / MEC2
    p = 1 / (1 + k * (1 - _MU))
    return p * p * (p + 1 / p - 1 + _MU ** 2), p


def _kn_mean_transfer(e):
    f, p = _kn_pdf(e)
    return float(np.trapezoid(f * (1 - p), _MU) / np.trapezoid(f, _MU))


_EK = np.geomspace(0.01, 10.5, 200)
_U = np.linspace(0, 1, 257)
_KNT = np.empty((200, 257))
for _i, _e in enumerate(_EK):
    _f, _ = _kn_pdf(_e)
    _c = np.concatenate([[0], np.cumsum(0.5 * (_f[1:] + _f[:-1]))])
    _KNT[_i] = np.interp(_U, _c / _c[-1], _MU)


def kn_cos(e, rng):
    x = (np.log(e) - math.log(0.01)) / (math.log(10.5 / 0.01)) * 199
    i = np.clip(x.astype(int), 0, 198)
    i = i + (rng.random(len(e)) < x - i)
    u = rng.random(len(e)) * 256
    j = np.minimum(u.astype(int), 255)
    return _KNT[i, j] + (u - j) * (_KNT[i, j + 1] - _KNT[i, j])


# ---------------------------------------------------------------- spectra
def _line_spectrum(shape, lo, hi):
    e = np.geomspace(lo, hi, 4000)
    y = shape(e) * e
    c = np.concatenate([[0], np.cumsum(0.5 * (y[1:] + y[:-1]) * np.diff(e))])
    return e, c / c[-1]


def prompt_shape(e):
    """Prompt fission photons of U-235, ENDF/B-VIII.0 (MF15 MT18, thermal)."""
    g = _prompt_table()
    return np.interp(e, g[0], g[1])


@functools.lru_cache(maxsize=None)
def _prompt_table():
    from common import data
    g = data.nuclear()["data_ch23"]["prompt_gamma_U235"]
    return np.array(g["E_MeV"], float), np.array(g["chi"], float)


@functools.lru_cache(maxsize=None)
def spectra() -> dict:
    return {"prompt": _line_spectrum(prompt_shape, 0.03, 9.9),
            "delayed": _line_spectrum(lambda e: np.exp(-1.1 * e), 0.05, 7.0),
            "cap_u235": _line_spectrum(prompt_shape, 0.03, 6.54),
            "cap_u238": _line_spectrum(prompt_shape, 0.03, 4.80)}


# Al: energy shares of rounded lines that add to S_n = 7.725 MeV, and Al-28
AL_LINES = (np.array([7.724, 4.5, 3.0, 1.0]), np.array([0.29, 0.36, 0.25, 0.10]))


def sample_energy(kind, n, rng):
    if kind in spectra():
        e, c = spectra()[kind]
        return np.interp(rng.random(n), c, e)
    if kind == "cap_h":
        return np.full(n, 2.2233)
    if kind == "al28":
        return np.full(n, 1.779)
    return rng.choice(AL_LINES[0], size=n, p=AL_LINES[1])


# ---------------------------------------------------------------- geometry
WATER, AL, MEAT, GRAPH, CELL_S, CELL_C, PELLET, WALL, VOID = range(9)


def materials(target: str | None, rho_t: float) -> list:
    u_s = 1950.0 / (23 * 6.3 * 0.051 * 60)                      # g U per cm3 meat
    al_m = u_s * 28.0 / 72.0
    rw = 0.9930
    w = {"H": 0.1119 * rw, "O": 0.8881 * rw}
    cell = PX * PY

    def smear(plates, al_extra):
        a_meat = plates * 6.3 * 0.051
        a_al = plates * (6.65 * 0.127 - 6.3 * 0.051) + 2 * 0.475 * 8.05 + al_extra
        a_w = cell - a_meat - a_al
        return {"H": w["H"] * a_w / cell, "O": w["O"] * a_w / cell, "U": u_s * a_meat / cell,
                "Al": (al_m * a_meat + 2.70 * a_al) / cell}
    comp = {"TeO2": {"Te": 0.79950, "O": 0.20050}, "MoO3": {"Mo": 0.66656, "O": 0.33344},
            "Lu2O3": {"Lu": 0.87938, "O": 0.12062}, "Cu": {"Cu": 1.0}, None: {"H": 0.1119, "O": 0.8881}}[target]
    return [("water", w), ("Al", {"Al": 2.70}), ("meat", {"U": u_s, "Al": al_m}),
            ("graphite", {"C": 1.7}), ("cell23", smear(23, 0.0)), ("cell17", smear(17, 4 * 0.127 * 6.65)),
            ("pellet", {k: v * rho_t for k, v in comp.items()}), ("wall", {"Al": 2.70}),
            ("void", {"O": 1e-9})]


class Geometry:
    """kind: 'plates' or 'smeared' (benchmark map), 'cylinder' (uniform smeared
    fuel 4.51-22.67 cm around a water hole), 'cylinder0' (no hole),
    'infinite' (smeared cell everywhere), 'lattice' (plates everywhere)."""

    def __init__(self, kind: str, r_pellet=0.0, r_wall_in=0.0, r_wall_out=0.0):
        self.kind, self.rp, self.ri, self.ro = kind, r_pellet, r_wall_in, r_wall_out
        from common import data
        rows = [r.split() for r in data.reg("ch11.core_map")]
        self.ny, self.hx = len(rows), 2 * 6
        g = np.zeros((self.ny, self.hx), int)                  # half pitches in x
        off = np.zeros((self.ny, self.hx))                     # left edge of the element (x)
        code = {"W": 0, "G": 3, "T": 4}
        for i, r in enumerate(rows):
            j = 0
            for tok in r:
                wd = 1 if tok.endswith("h") else 2
                c = code.get(tok, 2 if tok.startswith("C") else 1)
                if tok.endswith("h"):
                    c = 5
                g[i, j:j + wd] = c
                x_left = -3 * PX + j * PX / 2
                if c == 5 and j > 5:                           # right half: the cut side is left
                    x_left -= PX / 2
                off[i, j:j + wd] = x_left
                j += wd
        self.g, self.off = g, off

    def in_plate(self, xl, yl, control):
        """Material in one element; xl from its left edge, yl from its centre."""
        m = np.full(len(xl), WATER)
        u = xl - 0.025
        j = np.floor(u / 0.35)
        d = np.abs(u - (j + 0.5) * 0.35)
        inel = (j >= 0) & (j < 23) & (np.abs(yl) < 3.8)
        side = inel & (np.abs(yl) >= 3.325)
        mid = inel & ~side
        fuel = np.where(control, (j >= 3) & (j < 20), True)
        alp = np.where(control, (j == 0) | (j == 2) | (j == 20) | (j == 22), False)
        m[side] = AL
        pl = mid & (d < 0.0635)
        m[pl & (fuel | alp)] = AL
        m[pl & fuel & (d < 0.0255) & (np.abs(yl) < 3.15)] = MEAT
        return m

    def material(self, p):
        x, y, z = p[:, 0], p[:, 1], p[:, 2]
        k = self.kind
        if k == "infinite":
            return np.full(len(x), CELL_S)
        if k == "lattice":
            xl, yl = np.mod(x, PX), np.mod(y, PY) - PY / 2
            return self.in_plate(xl, yl, np.zeros(len(x), bool))
        r = np.hypot(x, y)
        m = np.full(len(x), WATER)
        core = np.abs(z) < H / 2
        if k.startswith("cylinder"):
            m[core & (r < 22.67) & (r >= (0 if k == "cylinder0" else 4.51))] = CELL_S
        else:
            i = np.floor((y + self.ny * PY / 2) / PY).astype(int)
            j = np.floor((x + 3 * PX) / (PX / 2)).astype(int)
            ok = core & (i >= 0) & (i < self.ny) & (j >= 0) & (j < self.hx)
            c = np.zeros(len(x), int)
            c[ok] = self.g[i[ok], j[ok]]
            m[c == 3] = GRAPH
            f = np.isin(c, (1, 2, 5))
            if k == "smeared":
                m[f] = np.where(c[f] == 2, CELL_C, CELL_S)
            elif f.any():
                xl = x[f] - self.off[i[f], j[f]]
                yl = y[f] + self.ny * PY / 2 - (i[f] + 0.5) * PY
                m[f] = self.in_plate(xl, yl, c[f] == 2)
        if self.rp > 0:
            m[r < self.ro] = WALL
            m[r < self.ri] = VOID
            m[r < self.rp] = PELLET
        return m


def fission_map():
    """Relative fission rate per mesh cell of Chapter 15's solution."""
    p = os.path.join(HERE, "data", "fission_map.npz")
    if not os.path.exists(p):
        from homayoun.chapters import load
        cores = load(15, "cores")
        s = cores.solve(cores.benchmark_map())
        mesh = s["mesh"]
        q = cores.cell_power(s)
        xe = mesh.x0 + np.concatenate([[0], np.cumsum(mesh.dx)])
        ye = mesh.y0 + np.concatenate([[0], np.cumsum(mesh.dy)])
        q = q.reshape(mesh.ny, mesh.nx)
        jx = np.flatnonzero(q.sum(0) > 0)
        jy = np.flatnonzero(q.sum(1) > 0)
        a, b, c, d = jx[0], jx[-1] + 1, jy[0], jy[-1] + 1
        np.savez_compressed(p, xe=xe[a:b + 1], ye=ye[c:d + 1], q=q[c:d, a:b] / q.sum())
    z = np.load(p)
    return z["xe"], z["ye"], z["q"]


# ---------------------------------------------------------------- one batch
def run_batch(a):
    case, n, seed = a
    rng = np.random.default_rng(seed)
    geo = Geometry(case["geometry"], *case.get("radii", (0, 0, 0)))
    mats = Mats(materials(case.get("target"), case.get("rho", 1.0)))
    present = {"infinite": [CELL_S], "lattice": [WATER, AL, MEAT], "cylinder": [WATER, CELL_S],
               "cylinder0": [WATER, CELL_S], "smeared": [WATER, CELL_S, CELL_C, GRAPH],
               "plates": [WATER, AL, MEAT, GRAPH]}[case["geometry"]]
    m_out = mats.tot[present].max(0)
    has_p = geo.rp > 0
    r_z = geo.ro + 0.02 if has_p else 0.0
    m_in = mats.tot[[WATER, PELLET, WALL]].max(0) if has_p else None
    comps = case["source"]
    names = list(comps)
    pr = np.array([comps[c] for c in names])
    pr = pr / pr.sum()
    kind = rng.choice(len(names), size=n, p=pr)
    e = np.empty(n)
    for i, c in enumerate(names):
        s = kind == i
        e[s] = sample_energy(c, int(s.sum()), rng)
    if case["geometry"] in ("infinite", "lattice"):
        want = np.array([{"cap_h": WATER, "cap_al": AL, "al28": AL}.get(c, MEAT) for c in names])[kind]
        p = np.empty((n, 3))
        todo = np.arange(n)
        while len(todo):
            q = np.column_stack([rng.random(len(todo)) * PX, rng.random(len(todo)) * PY, np.zeros(len(todo))])
            ok = np.ones(len(todo), bool) if case["geometry"] == "infinite" else geo.material(q) == want[todo]
            p[todo[ok]] = q[ok]
            todo = todo[~ok]
    elif case.get("born") == "trap":                # H-1 captures in the trap water
        hx, hy, a = PX / 2, PY / 2, 0.953            # (a / sin a)^2 = 1.36, the centre / mean of Ch 17
        p = np.column_stack([hx / a * np.arcsin(math.sin(a) * (2 * rng.random(n) - 1)),
                             hy / a * np.arcsin(math.sin(a) * (2 * rng.random(n) - 1)), np.zeros(n)])
    elif case["geometry"].startswith("cylinder"):
        r0 = 0.0 if case["geometry"] == "cylinder0" else 4.51
        r = np.sqrt(r0 ** 2 + rng.random(n) * (22.67 ** 2 - r0 ** 2))
        t = rng.random(n) * 2 * np.pi
        p = np.column_stack([r * np.cos(t), r * np.sin(t), np.zeros(n)])
    else:
        xe, ye, q = fission_map()
        c = np.concatenate([[0], np.cumsum(q.ravel())])
        c /= c[-1]
        want = np.array([{"cap_h": WATER, "cap_al": AL, "al28": AL}.get(cc, MEAT) for cc in names])[kind]
        p = np.empty((n, 3))
        todo = np.arange(n)
        while len(todo):
            k = np.searchsorted(c, rng.random(len(todo)), side="right") - 1
            iy, ix = np.divmod(np.clip(k, 0, q.size - 1), q.shape[1])
            pt = np.column_stack([xe[ix] + rng.random(len(todo)) * (xe[ix + 1] - xe[ix]),
                                  ye[iy] + rng.random(len(todo)) * (ye[iy + 1] - ye[iy]),
                                  np.zeros(len(todo))])
            ok = np.ones(len(todo), bool) if case["geometry"] == "smeared" else geo.material(pt) == want[todo]
            p[todo[ok]] = pt[ok]
            todo = todo[~ok]
    if case["geometry"] not in ("infinite", "lattice"):
        s = math.sin(math.pi * H / 2 / HEXT)
        p[:, 2] = HEXT / math.pi * np.arcsin(s * (2 * rng.random(n) - 1))
    w = 1.0 / e
    d = _iso(n, rng)
    dep = np.zeros(9)
    ring = np.zeros(NRING)                          # energy left in rings of equal area of the pellet
    spec = np.zeros(len(SPEC_EDGES) - 1)            # energy fluence x weight, track length
    cell_spec = np.zeros((9, len(SPEC_EDGES) - 1))  # collision estimator of track length x E by material
    rt, zt = case.get("tally", (0.9, 10.0))
    lim = np.array([80.0, 80.0, 80.0])
    inf = case["geometry"] in ("infinite", "lattice")
    leak = 0.0
    for _ in range(100000):
        if len(e) == 0:
            break
        ie = np.clip(((np.log(e) - LEG[0]) / DLE + 0.5).astype(int), 0, NE - 1)
        if has_p:
            r2 = p[:, 0] ** 2 + p[:, 1] ** 2
            inside = r2 < r_z ** 2
            maj = np.where(inside, m_in[ie], m_out[ie])
        else:
            maj = m_out[ie]
        s = -np.log(1 - rng.random(len(e))) / maj
        stop = np.zeros(len(e), bool)
        if has_p:
            a2 = d[:, 0] ** 2 + d[:, 1] ** 2 + 1e-30
            b = p[:, 0] * d[:, 0] + p[:, 1] * d[:, 1]
            disc = b * b - a2 * (r2 - r_z ** 2)
            sq = np.sqrt(np.maximum(disc, 0))
            t_in = np.where((~inside) & (disc > 0) & (b < 0), (-b - sq) / a2, np.inf)
            t_ex = np.where(inside, (-b + sq) / a2, np.inf)
            lim_s = np.minimum(t_in, t_ex) + 1e-7
            stop = lim_s < s
            s = np.where(stop, lim_s, s)
        if not inf and not has_p:
            _track(p, d, s, e, w, rt, zt, spec)
        p = p + d * s[:, None]
        if not inf:
            out = (np.abs(p) > lim).any(1)
            if out.any():
                leak += float((w * e)[out].sum())
                k = ~out
                p, d, e, w, ie, maj, stop = p[k], d[k], e[k], w[k], ie[k], maj[k], stop[k]
        if len(e) == 0:
            break
        mt = geo.material(p)
        xt = mats.tot[mt, ie]
        real = (~stop) & (rng.random(len(e)) * maj < xt)
        if inf:                                              # collision estimator of the flux
            r_ = ~stop
            b_ = np.clip(np.searchsorted(SPEC_EDGES, e[r_]) - 1, 0, len(spec) - 1)
            np.add.at(cell_spec, (mt[r_], b_), (w * e / maj)[r_])
        if not real.any():
            continue
        q = np.flatnonzero(real)
        m, i = mt[q], ie[q]
        u = rng.random(len(q)) * mats.tot[m, i]
        isC = u < mats.inc[m, i]
        isP = (~isC) & (u < mats.inc[m, i] + mats.pe[m, i])
        isN = ~(isC | isP)
        if has_p and not inf:
            okz = np.abs(p[q, 2]) < zt
        else:
            okz = np.ones(len(q), bool)
        kill = np.zeros(len(e), bool)
        add = []
        c = q[isC]
        if len(c):
            mu = kn_cos(e[c], rng)
            e1 = e[c] / (1 + e[c] / MEC2 * (1 - mu))
            _dep(dep, mt[c], (e[c] - e1) * w[c], okz[isC])
            _ring(ring, p[c], mt[c], (e[c] - e1) * w[c], okz[isC], geo.rp)
            e[c] = e1
            d[c] = _rotate(d[c], mu, rng)
        c = q[isP]
        if len(c):
            f = rng.random(len(c)) < mats.pk[mt[c], ie[c]]
            ek = np.where(f, mats.ek[mt[c]], 0.0)
            ek = np.where(ek < e[c], ek, 0.0)
            _dep(dep, mt[c], (e[c] - ek) * w[c], okz[isP])
            _ring(ring, p[c], mt[c], (e[c] - ek) * w[c], okz[isP], geo.rp)
            e[c] = ek
            d[c] = _iso(len(c), rng)
        c = q[isN]
        if len(c):
            _dep(dep, mt[c], np.maximum(e[c] - 2 * MEC2, 0) * w[c], okz[isN])
            _ring(ring, p[c], mt[c], np.maximum(e[c] - 2 * MEC2, 0) * w[c], okz[isN], geo.rp)
            e[c] = MEC2
            nd = _iso(len(c), rng)
            d[c] = nd
            add = [p[c].copy(), -nd, e[c].copy(), w[c].copy()]
        low = e < E_CUT
        if low.any():
            lq = np.flatnonzero(low)
            oz = (np.abs(p[lq, 2]) < zt) if has_p else np.ones(len(lq), bool)
            _dep(dep, mt[lq], e[lq] * w[lq], oz)
            _ring(ring, p[lq], mt[lq], e[lq] * w[lq], oz, geo.rp)
            k = ~low
            p, d, e, w = p[k], d[k], e[k], w[k]
        if add:
            p = np.concatenate([p, add[0]])
            d = np.concatenate([d, add[1]])
            e = np.concatenate([e, add[2]])
            w = np.concatenate([w, add[3]])
    return dep / n, spec / n, cell_spec / n, leak / n, ring / n


def _dep(dep, m, v, ok):
    """Pellet and wall only within |z| < z_tally; the rest everywhere."""
    s = ok | (m < PELLET)
    np.add.at(dep, m[s], v[s])


def _ring(ring, p, m, v, ok, rp):
    """Where in the pellet the energy stays: rings of equal area."""
    s = ok & (m == PELLET)
    if s.any():
        x = (p[s, 0] ** 2 + p[s, 1] ** 2) / rp ** 2
        np.add.at(ring, np.clip((x * NRING).astype(int), 0, NRING - 1), v[s])


def _iso(n, rng):
    mu = 2 * rng.random(n) - 1
    t = 2 * np.pi * rng.random(n)
    s = np.sqrt(1 - mu * mu)
    return np.column_stack([s * np.cos(t), s * np.sin(t), mu])


def _rotate(d, mu, rng):
    n = len(mu)
    t = 2 * np.pi * rng.random(n)
    s = np.sqrt(np.maximum(0, 1 - mu * mu))
    a = np.where((np.abs(d[:, 2]) < 0.9)[:, None], [[0.0, 0.0, 1.0]], [[1.0, 0.0, 0.0]])
    u = np.cross(a, d)
    u /= np.linalg.norm(u, axis=1)[:, None]
    v = np.cross(d, u)
    o = mu[:, None] * d + s[:, None] * (np.cos(t)[:, None] * u + np.sin(t)[:, None] * v)
    return o / np.linalg.norm(o, axis=1)[:, None]


def _track(p, d, s, e, w, rt, zt, spec):
    """Track length of every flight inside the cylinder r < rt, |z| < zt."""
    a = d[:, 0] ** 2 + d[:, 1] ** 2 + 1e-30
    b = p[:, 0] * d[:, 0] + p[:, 1] * d[:, 1]
    disc = b * b - a * (p[:, 0] ** 2 + p[:, 1] ** 2 - rt * rt)
    h = np.flatnonzero(disc > 0)
    if not len(h):
        return
    sq = np.sqrt(disc[h])
    t0 = np.maximum((-b[h] - sq) / a[h], 0)
    t1 = np.minimum((-b[h] + sq) / a[h], s[h])
    dz = d[h, 2]
    dz = np.where(np.abs(dz) < 1e-12, 1e-12, dz)
    za, zb = (-zt - p[h, 2]) / dz, (zt - p[h, 2]) / dz
    t0 = np.maximum(t0, np.minimum(za, zb))
    t1 = np.minimum(t1, np.maximum(za, zb))
    ln = t1 - t0
    k = ln > 0
    if k.any():
        v = h[k]
        b_ = np.clip(np.searchsorted(SPEC_EDGES, e[v]) - 1, 0, len(spec) - 1)
        np.add.at(spec, b_, (w[v] * e[v]) * ln[k])


# ---------------------------------------------------------------- the cases
def source_shares() -> dict:
    """MeV per fission of each photon family born in the core (l_capture)."""
    from l_capture import budget
    b = budget()
    c, s = b["caps"], b["sn"]
    return {"prompt": b["e"]["EGP"], "delayed": b["e"]["EGD"], "cap_u235": c["U-235"] * s["U-235"],
            "cap_u238": c["U-238"] * s["U-238"], "cap_h": c["H-1"] * s["H-1"],
            "cap_al": c["Al-27"] * s["Al-27"], "al28": b["al28_g"]}


def cases() -> dict:
    src = source_shares()
    out = {k: {"geometry": k, "source": src} for k in
           ("infinite", "lattice", "cylinder0", "cylinder", "smeared", "plates")}
    out["trap_h"] = {"geometry": "plates", "source": {"cap_h": 1.0}, "born": "trap"}
    caps = {"TeO2": (4.13, 0.6), "MoO3": (3.283, 0.6), "Cu": (8.96, 0.15), "Lu2O3": (5.652, 0.04)}
    for t, (rho, r) in caps.items():
        out["capsule_" + t] = {"geometry": "plates", "source": src, "target": t, "rho": rho,
                               "radii": (r, r + 0.005, r + 0.105), "tally": (0.0, 15.0)}
    return out


SIZES = {"infinite": 4, "lattice": 8, "cylinder0": 24, "cylinder": 24, "smeared": 24, "plates": 90,
         "trap_h": 12, "capsule_TeO2": 90, "capsule_MoO3": 60, "capsule_Cu": 90, "capsule_Lu2O3": 150}


def main() -> None:
    quick = "--quick" in sys.argv
    only = [a for a in sys.argv[1:] if not a.startswith("--")]
    cs = cases()
    fission_map()
    res = {}
    if os.path.exists(OUT) and (only or "--missing" in sys.argv):
        res = json.load(open(OUT))
    with mp.Pool(min(30, os.cpu_count() or 4)) as pool:
        for i, (name, c) in enumerate(cs.items()):
            if (only and name not in only) or ("--missing" in sys.argv and name in res):
                continue
            nb = max(4, SIZES[name] // (20 if quick else 1))
            n = 100000
            r = pool.map(run_batch, [(c, n, [2023, i, b]) for b in range(nb)], chunksize=1)
            dep = np.array([x[0] for x in r])
            sp = np.array([x[1] for x in r])
            cs_ = np.array([x[2] for x in r])
            lk = np.array([x[3] for x in r])
            rg = np.array([x[4] for x in r])
            g = 10                                  # groups of batches for the standard error
            m = nb // g * g if nb >= g else nb
            res[name] = {"n": nb * n, "deposit": dep.mean(0).tolist(),
                         "deposit_se": (dep.std(0, ddof=1) / math.sqrt(nb)).tolist(),
                         "spectrum": sp.mean(0).tolist(),
                         "spectrum_batches": sp[:m].reshape(min(g, nb), -1, sp.shape[1]).mean(1).tolist(),
                         "cell_spectrum": cs_.mean(0).tolist(), "leak": float(lk.mean()),
                         "rings": rg.mean(0).tolist(),
                         "rings_se": (rg.std(0, ddof=1) / math.sqrt(nb)).tolist(),
                         "case": {k: v for k, v in c.items()}}
            if not quick:                           # keep what is done
                json.dump(res, open(OUT, "w"))
            print(name, nb * n, "sum", dep.mean(0).sum() + lk.mean(), dep.mean(0).round(5), flush=True)
    if not quick:
        os.makedirs(os.path.dirname(OUT), exist_ok=True)
        json.dump(res, open(OUT, "w"))


if __name__ == "__main__":
    main()
