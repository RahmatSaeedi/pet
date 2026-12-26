r"""Photons scattered in the lead pot: a point source of 511 keV photons in the middle of a spherical lead shell.
Every history is followed until it is absorbed or leaves the shell (no variance reduction).  Physics list of Chapter 33: Klein-Nishina on
free electrons, photoelectric absorption on the spot, no coherent scattering, no fluorescence.  Air and floor are left out.
A photon that leaves with impact parameter b crosses the sphere of radius r at an angle with cosine sqrt(1 - b^2/r^2); that cosine
turns the count into fluence at r.  Result: kerma rate with lead over kerma rate without lead, at the same place.
Raw strings only.  Run from the project root: python -X utf8 companion/ch61/shell_mc.py"""
import math

import numpy as np

import common as c

M = c.M33
LEAD = M.make_medium("lead")
E0 = 0.511


def shell(x_mm, r_out_cm, dets_cm, n, seed, batches=20):
    """{r: (transmission with scatter, standard error)} and the transmission without scatter."""
    rng = np.random.default_rng(seed)
    r_in = r_out_cm - x_mm / 10.0
    per = n // batches
    res = {r: np.zeros(batches) for r in dets_cm}
    k0 = float(M.air_kerma_response(E0))
    for b in range(batches):
        d = M._iso(per, rng)
        p = d * r_in
        E = np.full(per, E0)
        while E.size:
            s = -np.log(rng.uniform(size=E.size)) / LEAD.mu(E)
            # way to the outer sphere, and to the inner one if the photon heads into the hollow
            pd = np.einsum("ij,ij->i", p, d)
            p2 = np.einsum("ij,ij->i", p, p)
            out = -pd + np.sqrt(np.maximum(pd ** 2 - p2 + r_out_cm ** 2, 0.0))
            disc = pd ** 2 - p2 + r_in ** 2
            t1 = np.where(disc > 0, -pd - np.sqrt(np.maximum(disc, 0.0)), np.inf)
            enters = (pd < 0) & (disc > 0) & (t1 > 1e-9)
            t2 = np.where(enters, -pd + np.sqrt(np.maximum(disc, 0.0)), 0.0)
            gap = np.where(enters, t2 - np.where(enters, t1, 0.0), 0.0)
            way = np.where(enters & (s > np.where(enters, t1, np.inf)), s + gap, s)
            esc = way >= out
            if esc.any():
                q2 = np.maximum(p2[esc] - pd[esc] ** 2, 0.0)          # impact parameter squared
                for r in dets_cm:
                    cs = np.sqrt(np.maximum(1.0 - q2 / r ** 2, 1e-4))
                    res[r][b] += float(np.sum(M.air_kerma_response(E[esc]) / cs))
            k = ~esc
            p, d, E, way = p[k] + d[k] * way[k][:, None], d[k], E[k], way[k]
            if not E.size:
                break
            hit = rng.uniform(size=E.size) < LEAD.mu(E, "incoh") / LEAD.mu(E)
            p, d, E = p[hit], d[hit], E[hit]
            if not E.size:
                break
            ct = M.kn_sample_cos(E, rng)
            E = E / (1.0 + E / M.ME_C2 * (1.0 - ct))
            d = M._rotate(d, ct, rng)
            keep = E > max(LEAD.e_cut, 0.021)
            p, d, E = p[keep], d[keep], E[keep]
    t0 = math.exp(-float(LEAD.mu(E0)) * x_mm / 10.0)
    return {r: (float(v.mean() / per / k0), float(v.std(ddof=1) / math.sqrt(batches) / per / k0)) for r, v in res.items()}, t0


if __name__ == "__main__":
    r = c.Report()
    r.line("Lead shell round a point source of 511 keV photons: transmission with scattered photons")
    V = {}
    r.kv("mu of lead without coherent scattering (Chapter 33)", float(LEAD.mu(E0)), ".4f", "1/cm")
    r.kv("mu of lead with coherent scattering (Chapter 34)", c.MU_PB, ".4f", "1/cm")
    R = c.PK["R_out_cm"]
    N = 6_000_000
    rows = []
    for i, x in enumerate((10.0, 20.0, 25.0, 30.0, 40.0)):
        n = N * (1 if x < 35 else 3)
        t, t0 = shell(x, R, (R + 1e-6, R + 100.0, R + 150.0), n, 6100 + i)
        far = t[R + 100.0]
        sur = t[R + 1e-6]
        narrow = math.exp(-c.MU_PB * x / 10.0)
        rows.append([x, narrow, t0, far[0], far[1], sur[0], sur[1], far[0] / narrow])
        V[f"{x:.0f}"] = dict(narrow=narrow, nocoh=t0, far=far[0], far_se=far[1], surf=sur[0], surf_se=sur[1])
        print(rows[-1], flush=True)
    r.table(["Pb mm", "narrow", "no coh", "at 1 m", "se", "surface", "se", "1 m/narrow"], rows, [".0f", ".5f", ".5f", ".5f", ".5f", ".5f", ".5f", ".3f"])
    r.kv("histories per thickness (three times as many at 40 mm)", N, "d")
    r.save(c.out("shell_mc"))
    c.save_values("shell", V)
