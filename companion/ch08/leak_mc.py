"""Which leakage formula is right for a bare core of this size? A Monte Carlo
answer with the SAME cross sections as the other routes of the lesson.

Bare box of the HRR fuel region, homogenised mixture, vacuum outside. Neutrons
are followed from fission energy to 0.625 eV with free-nucleus elastic
scattering (isotropic in the CM), survival weighting for absorption, then as one
thermal group with isotropic scattering at the transport cross section. The
fission sites of one generation start the next, so the source shape is not
assumed. What differs from the diffusion routes: flights are flown, not
diffused, and the edge is a real edge. What is the same: data, mixture, the
thermal constants and the model simplifications (no inelastic scattering, no
U-235 resonances). So this tests the formulas, not the data.

    python companion/ch08/leak_mc.py
"""
from __future__ import annotations

import math

import numpy as np

from common import MASS_RATIO, data, mixture, model, nu_bar, nxv, thermal_constants
import finegroup as fgm
from mg_buckling import constants
from story import _walk, mixture_tables, nuclide_list, sampler
from homayoun.report import Report, write_csv
from we6_nonleakage import solve as solve6, thermal_D

N_HIST, N_GEN, N_SKIP, SEED = 40000, 60, 15, 808


def run(box, seed=SEED, n=N_HIST, gens=N_GEN, skip=N_SKIP, cyl=None):
    """box = three edges (cm), or cyl = (radius, height); neither: infinite medium."""
    mix = mixture()
    T = float(data.reg("slowing08.temperature_K"))
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    Eg, s, a, sf = mixture_tables(mix, T)
    lg0, dlg = math.log(Eg[0]), math.log(Eg[1] / Eg[0])
    names = list(s)
    S = np.array([s[k] for k in names])
    Sc = np.cumsum(S, 0)
    Ss = Sc[-1]
    Sa = sum(a.values())
    St = Ss + Sa
    Am = np.array([MASS_RATIO[k] for k in names])
    nu = nu_bar()
    th = thermal_constants(mix, T)
    Str = 1 / (3 * thermal_D(mix))
    rng = np.random.default_rng(seed)
    samp = sampler()
    half = np.array(box) / 2 if box else None
    if cyl:
        Rc, hz = cyl[0], cyl[1] / 2
        inside = lambda p: (p[:, 0] ** 2 + p[:, 1] ** 2 < Rc ** 2) & (np.abs(p[:, 2]) < hz)
        rr, fi = Rc * np.sqrt(rng.random(n)), 2 * math.pi * rng.random(n)
        pos = np.stack([rr * np.cos(fi), rr * np.sin(fi), hz * (2 * rng.random(n) - 1)], 1)
    elif box:                                          # cosine start
        inside = lambda p: (np.abs(p) < half).all(1)
        pos = np.stack([2 * h / math.pi * np.arcsin(2 * rng.random(n) - 1) for h in half], 1)
    else:
        pos = np.zeros((n, 3))
    ks, reach, fates = [], [], []
    keys = list(a)
    for g in range(gens):
        fate = dict.fromkeys(["leak_fast", *keys, "leak_th", "abs_th"], 0.0)
        E = samp(rng, n)
        w = rng.normal(size=(n, 3))
        w /= np.linalg.norm(w, axis=1)[:, None]
        W = np.ones(n)
        x = pos.copy()
        fis_pos, fis_w = [], []
        live = np.arange(n)
        got = 0.0
        tx, tW = [], []
        while live.size:
            i = np.clip(((np.log(E[live]) - lg0) / dlg).astype(int), 0, len(Eg) - 1)
            st = St[i]
            x[live] += w[live] * (-np.log(rng.random(live.size)) / st)[:, None]
            if box or cyl:
                ok = inside(x[live])
                fate["leak_fast"] += W[live[~ok]].sum()
                live, i, st = live[ok], i[ok], st[ok]
            for key in keys:
                fate[key] += (W[live] * a[key][i] / st).sum()
            fis_pos.append(x[live].copy())
            fis_w.append(W[live] * nu * sf[i] / st)
            W[live] *= Ss[i] / st
            xr = rng.random(live.size) * Ss[i]
            A = Am[(xr[None, :] > Sc[:, i]).sum(0)]
            mu = 2 * rng.random(live.size) - 1
            al = ((A - 1) / (A + 1)) ** 2
            w[live] = model.rotate(w[live], (1 + A * mu) / np.sqrt(A * A + 2 * A * mu + 1), rng)
            E[live] *= ((1 + al) + (1 - al) * mu) / 2
            down = E[live] <= Ec
            t = live[down]
            tx.append(x[t].copy())
            tW.append(W[t].copy())
            got += W[t].sum()
            live = live[~down]
        reach.append(got / n)
        xt, Wt = np.concatenate(tx), np.concatenate(tW)
        pa = th["sig_a"] / Str
        while Wt.size:
            w = rng.normal(size=(len(Wt), 3))
            w /= np.linalg.norm(w, axis=1)[:, None]
            xt = xt + w * (-np.log(rng.random(len(Wt))) / Str)[:, None]
            if box or cyl:
                ok = inside(xt)
                fate["leak_th"] += Wt[~ok].sum()
                xt, Wt = xt[ok], Wt[ok]
            fate["abs_th"] += (Wt * pa).sum()
            fis_pos.append(xt.copy())
            fis_w.append(Wt * th["nu_sig_f"] / Str)
            Wt = Wt * (1 - pa)
            keep = Wt > 0.05
            rr = rng.random(len(Wt)) < 0.5                 # roulette below 0.05
            Wt = np.where(keep, Wt, 2 * Wt)
            ok = keep | rr
            xt, Wt = xt[ok], Wt[ok]
            if Wt.size and Wt.max() < 1e-6:
                break
        fp, fw = np.concatenate(fis_pos), np.concatenate(fis_w)
        ks.append(fw.sum() / n)
        fates.append([v / n for v in fate.values()])
        pos = fp[rng.choice(len(fw), n, p=fw / fw.sum())]
    k, q = np.array(ks[skip:]), np.array(reach[skip:])
    m = len(k)
    return (k.mean(), k.std(ddof=1) / math.sqrt(m), q.mean(), q.std(ddof=1) / math.sqrt(m),
            dict(zip(fate, np.mean(fates[skip:], axis=0))))


def mixture_scatterers(with_u238=True):
    """Scatterers of the mixture, with the cross sections of the solver: H and O
    from the ENDF table, constant Al, and the elastic cross section of U-238 with
    its resonances (293.6 K)."""
    mix = mixture()
    nl = nuclide_list([(k, mix[k]) for k in ("H-1", "O-16")])
    al = mix["Al-27"] * model.BARN * nxv("Al-27", "sigma_s_free")      # constant, as in the solver
    nl.append((float(MASS_RATIO["Al-27"]), lambda e: np.full(np.shape(e), al)))
    if with_u238:
        Eg, s, _, _ = mixture_tables(mix, float(data.reg("slowing08.temperature_K")))
        lg0, dlg = math.log(Eg[0]), math.log(Eg[1] / Eg[0])
        tab = s["U-238"]
        nl.append((float(MASS_RATIO["U-238"]),
                   lambda e: tab[np.clip(((np.log(e) - lg0) / dlg).astype(int), 0, len(tab) - 1)]))
    return nl


def mixture_age(n=200000, seed=909, with_u238=True):
    """<r^2>/6 of the mixture (Monte Carlo) and the part of the first flight."""
    nl = mixture_scatterers(with_u238)
    Ec = float(data.reg("slowing08.thermal_cutoff_eV"))
    rng = np.random.default_rng(seed)
    E0 = sampler()(rng, n)
    l1 = 1 / sum(f(E0) for _, f in nl)
    t, e = _walk(rng, n, E0, nl, Ec)
    cut, _ = _walk(np.random.default_rng(seed + 1), n, E0, nl, Ec, True)
    return t, e, float(np.mean(2 * l1 ** 2) / 6), cut


def routes(box):
    """k of the box by age theory, modified one-group and 34-group diffusion,
    with the extrapolation distance of the thermal group and of the fast group."""
    s = solve6()
    T = float(data.reg("slowing08.temperature_K"))
    fg = fgm.build(mixture(), T)
    fine = fgm.broad_map(fg["edges"], [float(e) for e in fg["edges"]])
    c, D = constants(fg, fine, s["Dth"], "tr")
    two = fgm.collapse_all(fg, fgm.broad_map(fg["edges"], [2.0e7, 0.625]))
    Dfast = two["inv_tr"][0] / 3
    tau, L2, kinf = s["rows"][0][1], s["L2"], s["k_inf"]
    out = []
    for name, D_ in (("thermal", s["Dth"]), ("fast", Dfast)):
        d = 2.13 * D_
        B2 = model.buckling_box(*[v + 2 * d for v in box])
        k34 = model.k_with_buckling(c["sig_t"], c["S"], c["nu_sig_f"], c["chi"], D, B2)[0]
        out.append([name, d, B2, kinf * math.exp(-B2 * tau) / (1 + B2 * L2),
                    kinf / (1 + B2 * (tau + L2)), k34])
    return out


def main():
    px, py = [float(v) / 10 for v in str(data.reg("hrr.pitch")).split("x")]
    nx, ny = [int(v) for v in str(data.reg("hrr.grid")).split("x")]
    box = (nx * px, ny * py, float(data.reg("hrr.active_height")) / 10)
    r = Report()
    r.line(f"Monte Carlo k of the bare box {box[0]:.1f} x {box[1]:.1f} x {box[2]:.1f} cm")
    r.line(f"{N_HIST} histories x {N_GEN - N_SKIP} counted generations (infinite medium: 23), seed {SEED}")
    k0, e0, q0, f0, h0 = run(None, gens=25, skip=2)
    k1, e1, q1, f1, h1 = run(box)
    r.table(["case", "k", "+-", "reach 0.625 eV", "+-"],
            [["infinite medium", k0, e0, q0, f0], ["bare box", k1, e1, q1, f1]],
            ["", ".4f", ".4f", ".4f", ".4f"])
    r.kv("k(box)/k(infinite)", k1 / k0, ".4f")
    r.kv("reach(box)/reach(infinite)", q1 / q0, ".4f")
    r.line()
    r.line("fate of 100 fission neutrons")
    r.table(["fate", "infinite", "bare box"],
            [[key, 100 * h0[key], 100 * h1[key]] for key in h0], ["", ".1f", ".1f"])
    r.line()
    r.line("same box, deterministic routes, two choices of the edge distance d")
    r.table(["d from", "d cm", "B2 1/cm2", "age exp", "1/(1+M2B2)", "34 groups"], routes(box),
            ["", ".2f", ".5f", ".3f", ".3f", ".3f"])
    tau = solve6()["rows"][0][1]
    tmc, emc, ff, cut = mixture_age()
    t0, e0_, _, _ = mixture_age(with_u238=False)
    r.line()
    r.line("age of the mixture to 0.625 eV, without absorption (cm2)")
    r.kv("age theory", tau, ".1f")
    r.kv("Monte Carlo", tmc, ".1f")
    r.kv("statistical error", emc, ".1f")
    r.kv("first flight 2 l^2/6", ff, ".1f")
    r.kv("Monte Carlo without the first flight", cut, ".1f")
    r.kv("Monte Carlo, U-238 scattering left out", t0, ".1f")
    r.kv("statistical error", e0_, ".1f")
    r.line()
    r.line("fast non-leakage, to be compared with reach(box)/reach(infinite)")
    rt = routes(box)
    r.table(["edge distance", "tau", "exp(-B2 tau)", "1/(1+B2 tau)"],
            [[f"{a[0]} {a[1]:.2f} cm", t, math.exp(-a[2] * t), 1 / (1 + a[2] * t)] for a in rt for t in (tau, tmc)],
            ["", ".1f", ".3f", ".3f"])
    r.kv("last cell / reach(box)/reach(infinite) - 1", (1 / (1 + rt[1][2] * tmc)) / (q1 / q0) - 1, "+.3f")
    r.kv("rms distance sqrt(6 tau), Monte Carlo", math.sqrt(6 * tmc), ".1f", "cm")
    r.save("companion/ch08/expected/leak_mc.txt")
    write_csv("diagrams/data/ch08-fates.csv", ["k", "inf", "box"],
              [[j, 100 * h0[key], 100 * h1[key]] for j, key in enumerate(h0)])


if __name__ == "__main__":
    main()
