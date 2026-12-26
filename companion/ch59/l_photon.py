r"""Photon Monte Carlo of the real cover: a straight plug of F-18 solution (line source, 0.5 MeV as in the build-up of Chapter 33),
concrete from the plug upwards, the person 0.5 m above its middle.  Every collision sends its expected contribution to the
detector (next-event estimator of Chapter 33, whose cross sections, sampling and kerma response are used); the detector lies in
air at least 17 cm above the concrete, so the estimator has no singularity.  Two cases: nothing under the plug, and
concrete under it.  A second run takes the point source of the build-up tables and removes the concrete behind the detector,
to separate the two causes of the smaller slab build-up."""
import math

import numpy as np

import common as c
import model as m

M = c.M33
med = M.make_medium("concrete")
E0 = 0.5
MU0 = float(med.mu(E0))
r = c.Report()
V = {}
ELL = c.values("line")["ell"] * 100.0                       # cm
DET = 50.0                                                 # cm


def emit_line(n, rng):
    """Position along the plug, drawn as 1/(d2 + z2), and the weight that restores a uniform plug."""
    tm = math.atan(ELL / 2 / DET)
    y = DET * np.tan(rng.uniform(-tm, tm, n))
    p = np.zeros((n, 3))
    p[:, 1] = y
    w = (DET ** 2 + y ** 2) * 2 * tm / DET / ELL           # (1/ELL) / pdf
    return p, w


def run(src, det_z, z0, z1, n_hist, seed, n_batch=20, r_kill=None, r_mean=0.1):
    """Collided air-kerma response per emitted photon at (0,0,det_z); concrete fills z0 < z < z1, no matter elsewhere."""
    rng = np.random.default_rng(seed)
    per = n_hist // n_batch
    out = np.zeros(n_batch)
    det = np.array([0.0, 0.0, det_z])
    R0 = r_mean / MU0                                       # inside this distance the 1/R2 is replaced by its sphere mean 3/R0^2
    for b in range(n_batch):
        pos, w = src(per, rng)
        dr = M._iso(per, rng)
        E = np.full(per, E0)
        while E.size:
            pos = pos + dr * (-np.log(rng.uniform(size=E.size)) / med.mu(E))[:, None]
            ok = (pos[:, 2] > z0) & (pos[:, 2] < z1)
            if r_kill:
                ok &= np.linalg.norm(pos, axis=1) < r_kill
            pos, dr, E, w = pos[ok], dr[ok], E[ok], w[ok]
            if not E.size:
                break
            mut = med.mu(E)
            pc = med.mu(E, "incoh") / mut
            v = det - pos
            R = np.linalg.norm(v, axis=1)
            om = v / R[:, None]
            ct = np.einsum("ij,ij->i", dr, om)
            Ep = E / (1.0 + E / M.ME_C2 * (1.0 - ct))
            path = R * np.minimum(1.0, (z1 - pos[:, 2]) / np.maximum(det_z - pos[:, 2], 1e-9)) if det_z > z1 else R
            g = np.where(R > R0, 1.0 / R ** 2, 3.0 / R0 ** 2)
            out[b] += float(np.sum(w * pc * M.kn_pdf_solid_angle(E, ct) * np.exp(-med.mu(Ep) * path) * g * M.air_kerma_response(Ep)))
            hit = rng.uniform(size=E.size) < pc               # 0.5 MeV: no pair production; the rest is absorbed
            pos, dr, E, w = pos[hit], dr[hit], E[hit], w[hit]
            ct = M.kn_sample_cos(E, rng)
            E = E / (1.0 + E / M.ME_C2 * (1.0 - ct))
            dr = M._rotate(dr, ct, rng)
            keep = E > max(med.e_cut, 0.021)
            pos, dr, E, w = pos[keep], dr[keep], E[keep], w[keep]
    out /= per
    return float(out.mean()), float(out.std(ddof=1) / math.sqrt(n_batch))


R1 = float(M.air_kerma_response(E0))
yy = (np.arange(4000) + 0.5) / 4000 * ELL - ELL / 2
BARE = R1 * float(np.mean(1.0 / (4 * math.pi * (DET ** 2 + yy ** 2))))


def uncollided(x):
    d2 = DET ** 2 + yy ** 2
    return R1 * float(np.mean(np.exp(-MU0 * x * np.sqrt(d2) / DET) / (4 * math.pi * d2)))


NH = 3_000_000
r.kv("mu of concrete at 0.5 MeV, no coherent (Chapter 33)", MU0, ".5f", "1/cm")
r.kv("histories per case", NH, "d")
for nm, z0 in (("nothing under the plug", 0.0), ("concrete under the plug", -40.0)):
    xs, ts, se = [20.0, 26.0, 29.0, 31.0, 33.0], [], []
    for i, x in enumerate(xs):
        a, s = run(emit_line, DET, z0, x, NH, 5900 + i + (100 if z0 else 0))
        t, dt = (uncollided(x) + a) / BARE, s / BARE
        ts.append(t)
        se.append(dt)
        r.kv(f"{nm}, cover {x:g} cm: transmission", f"{t:.5f} +- {dt:.5f}   (build-up {t * BARE / uncollided(x):.2f})", "", "")
    lt = np.log(ts)
    x100 = float(np.interp(math.log(100.0), -lt, xs))
    k = int(np.searchsorted(-lt, math.log(100.0)))
    slope = (lt[k - 1] - lt[k]) / (xs[k] - xs[k - 1])
    e100 = max(se[k] / ts[k], se[k - 1] / ts[k - 1]) / slope
    r.kv(f"  one hundredth reached at", f"{x100:.2f} +- {e100:.2f} cm", "", "")
    V[nm] = dict(x=xs, T=ts, se=se, x100=x100, e100=e100)

# the point source of the tables at four mean free paths, with and without concrete behind the detector
X = 4.0
d = X / MU0


def emit_point(n, rng):
    return np.zeros((n, 3)), np.ones(n)


unc = R1 * math.exp(-X) / (4 * math.pi * d ** 2)
big = 60.0 / MU0
NP = 15_000_000                                            # here the detector touches the concrete: more histories
r.kv("histories per point case", NP, "d")
for nm, z1 in (("point, concrete behind too", big), ("point, nothing behind", d)):
    a, s = run(emit_point, d, -big, z1, NP, 5950 + int(z1 > d), n_batch=60, r_kill=d + 12.0 / MU0, r_mean=0.3)
    V[nm] = [1 + a / unc, s / unc]
    r.kv(nm + ": build-up at 4 mean free paths", f"{1 + a / unc:.3f} +- {s / unc:.3f}", "", "")
V["wide beam, nothing behind"] = c.values("line")["bslab"][1]
r.kv("wide normal beam, nothing behind (Chapter 33's slab run, l_line.py)", V["wide beam, nothing behind"], ".3f")
p, q, s_ = V["point, concrete behind too"][0], V["point, nothing behind"][0], V["wide beam, nothing behind"]
ep, eq = V["point, concrete behind too"][1] / p, V["point, nothing behind"][1] / q
e1 = 100 * q / p * math.hypot(ep, eq)
r.kv("missing concrete takes; shape of the source takes", f"{(1 - q / p) * 100:.0f} +- {e1:.0f} %; {(1 - s_ / q) * 100:.0f} %", "", "")
V["takes"] = [1 - q / p, 1 - s_ / q, e1 / 100]
r.save(c.out("l_photon"))
c.save_values("photon", V)
