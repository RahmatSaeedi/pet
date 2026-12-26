"""Lessons 16-g-random, 16-g-sampling, 16-g-tracking, 16-h-tallies, 16-h-vr:
the Monte Carlo teaching programs of Chapter 16.

Outputs (companion/ch16/expected/): l_random, l_sampling, l_tracking,
l_tallies, l_vr.
"""
from __future__ import annotations

import math

import numpy as np

import l_workers
from common import cell_library, model, reg
from homayoun.report import Report, write_csv


# ------------------------------------------------------------------ l_random
def out_random():
    r = Report()
    r.line("Random numbers: linear congruential generators")
    # toy generator m = 16 (full period by the Hull-Dobell rules)
    toy = model.lcg(7, 16, a=5, c=3, m=16)
    r.line("toy LCG x' = (5 x + 3) mod 16, seed 7:")
    r.line("  " + " ".join(str(v) for v in toy))
    r.kv("period (5, 3, 16)", model.lcg_period(7, 5, 3, 16), "d")
    r.kv("period (5, 0, 16), seed 7", model.lcg_period(7, 5, 0, 16), "d")
    r.kv("period (4, 3, 16), seed 7", model.lcg_period(7, 4, 3, 16), "d")
    seed = reg("ch16.lcg_seed")
    xs = model.lcg(seed, 5)
    r.line()
    r.line(f"Park-Miller x' = 16807 x mod (2^31 - 1), seed {seed}:")
    r.table(["i", "x_i", "u_i = x_i/m"],
            [[i + 1, xs[i], xs[i] / model.PM_M] for i in range(5)],
            ["d", "d", ".6f"])
    r.kv("16807 x 12345", 16807 * seed, "d")
    r.kv("modulus m = 2^31 - 1", model.PM_M, "d")
    loop = model.lcg(seed, 1000)[-1]
    r.kv("x_1000 by 1000 steps", loop, "d")
    r.kv("x_1000 = 16807^1000 x0 mod m", model.lcg_skip(seed, 1000), "d")
    n = 200000
    u = np.array(model.lcg_uniform(seed, n))
    r.line()
    r.line(f"{n} Park-Miller numbers from the same seed:")
    r.kv("mean (exact 1/2)", u.mean(), ".5f")
    r.kv("variance (exact 1/12 = 0.08333)", u.var(), ".5f")
    r.kv("lag-1 correlation (exact 0)", np.corrcoef(u[:-1], u[1:])[0, 1], "+.5f")
    cnt, _ = np.histogram(u, bins=10, range=(0, 1))
    chi2 = float(np.sum((cnt - n / 10) ** 2 / (n / 10)))
    r.kv("chi-square, 10 bins (9 dof)", chi2, ".2f")
    from scipy import stats
    r.kv("P(chi-square this small or smaller)", stats.chi2.cdf(chi2, 9), ".3f")
    r.save("companion/ch16/expected/l_random.txt")


# ---------------------------------------------------------------- l_sampling
def out_sampling():
    lib = cell_library()
    meat, water = lib["meat"], lib["water"]
    r = Report()
    r.line("Sampling: distance, event, group, direction, energy")
    xi = 0.5
    r.kv("distance, xi = 0.5, meat G3", -math.log(xi) / meat.sig_t[2], ".4f", "cm")
    r.kv("distance, xi = 0.5, water G3", -math.log(xi) / water.sig_t[2], ".4f", "cm")
    r.kv("mean free path meat G3", 1 / meat.sig_t[2], ".4f", "cm")
    # discrete: outcome of a collision in water G2
    st = water.sig_t[1]
    pa = water.sig_a[1] / st
    p_stay = water.scat[1, 1] / st
    p_down = water.scat[1, 2] / st
    p = np.array([pa, p_stay, p_down])
    r.line()
    r.line("Collision in water, group G2 (Sigma_t = %.5f 1/cm):" % st)
    names = ["absorbed", "stays in G2", "to G3"]
    cum = np.cumsum(p)
    rng = np.random.default_rng(160101)
    xi_s = rng.random(100000)
    idx = np.searchsorted(cum / cum[-1], xi_s, side="right")
    freq = np.bincount(idx, minlength=3) / len(xi_s)
    r.table(["outcome", "p", "cumulative", "freq 1e5"],
            [[names[i], p[i], cum[i], freq[i]] for i in range(3)],
            ["s", ".5f", ".5f", ".5f"])
    r.kv("outcome for xi = 0.3", names[model.sample_discrete(p, 0.3)])
    r.kv("outcome for xi = 0.9", names[model.sample_discrete(p, 0.9)])
    # isotropic direction
    mu = model.isotropic_mu(rng.random(100000))
    r.line()
    r.kv("isotropic mu: mean (exact 0)", mu.mean(), "+.4f")
    r.kv("isotropic mu: mean mu^2 (exact 1/3)", (mu * mu).mean(), ".4f")
    # Maxwellian by rejection
    t = 0.0253
    e, eff = model.sample_maxwell_rejection(rng, t, 100000)
    c = 2 / math.sqrt(math.pi) * 1.5 ** 1.5 * math.exp(-0.5)
    r.line()
    r.line("Maxwellian energies (kT = 0.0253 eV) by rejection from e^(-E/1.5kT):")
    r.kv("envelope constant c (hand)", c, ".4f")
    r.kv("efficiency 1/c (hand)", 1 / c, ".4f")
    r.kv("efficiency observed", eff, ".4f")
    r.kv("mean energy / kT (exact 1.5)", e.mean() / t, ".4f")
    r.save("companion/ch16/expected/l_sampling.txt")


# ---------------------------------------------------------------- l_tracking
def out_tracking():
    """One thermal-group history in the reflective half cell, walked with the
    Park-Miller numbers; then the same idea with delta tracking."""
    lib = cell_library()
    names = ["meat", "clad", "water", "extra"]
    mats = [lib[n] for n in names]
    st = np.array([m.sig_t[2] for m in mats])
    sa = np.array([m.sig_a[2] for m in mats])
    edges = np.concatenate([[0.0], np.cumsum(lib["widths"])])
    x0, nmax = reg("ch16.walk")
    nums = iter(model.lcg_uniform(reg("ch16.lcg_seed"), 400))
    r = Report()
    r.line("One thermal history in the half cell (G3 only, no upscatter)")
    r.kv("faces cm", ", ".join(f"{v:.4f}" for v in edges))
    r.kv("Sigma_t G3 1/cm", ", ".join(f"{v:.4f}" for v in st))
    r.kv("Sigma_a G3 1/cm", ", ".join(f"{v:.4f}" for v in sa))
    x = x0
    reg_i = int(np.searchsorted(edges, x, side="right") - 1)
    mu = 2 * next(nums) - 1
    rows = []
    path = {n: 0.0 for n in names}
    for ev in range(int(nmax)):
        xi = next(nums)
        d = -math.log(xi) / st[reg_i]
        db = (edges[reg_i + 1] - x) / mu if mu > 0 else (edges[reg_i] - x) / mu
        if db < d:
            here = names[reg_i]
            path[here] += db
            x = edges[reg_i + 1] if mu > 0 else edges[reg_i]
            nxt = reg_i + (1 if mu > 0 else -1)
            if nxt < 0 or nxt > 3:
                mu = -mu                     # reflective face: mirror
                event = "reflect"
            else:
                reg_i = nxt
                event = "cross"
            rows.append([ev + 1, here, xi, d, db, x, event])
            continue
        path[names[reg_i]] += d
        x = x + mu * d
        xi2 = next(nums)
        pabs = sa[reg_i] / st[reg_i]
        if xi2 < pabs:
            rows.append([ev + 1, names[reg_i], xi, d, db, x, f"absorb({xi2:.3f})"])
            break
        mu = 2 * next(nums) - 1
        rows.append([ev + 1, names[reg_i], xi, d, db, x, f"scatter({xi2:.3f})"])
    mu0 = 2 * model.lcg_uniform(reg("ch16.lcg_seed"), 1)[0] - 1
    r.kv("start x cm, first mu = 2 u1 - 1", f"{x0:.4f}, {mu0:+.4f}")
    r.table(["ev", "region", "xi", "d_coll", "d_bound", "x after", "event"],
            rows, ["d", "s", ".4f", ".4f", ".4f", ".4f", "s"])
    r.line("path length by region cm: " + ", ".join(f"{names[i]} {path[names[i]]:.4f}"
                                                    for i in range(4)))
    # delta tracking: tentative-collision acceptance
    smaj = st.max()
    r.line()
    r.kv("delta tracking majorant Sigma_maj", smaj, ".5f", "1/cm")
    acc = st / smaj
    r.kv("acceptance Sigma_t/Sigma_maj", ", ".join(f"{v:.4f}" for v in acc))
    # check: delta tracking samples the same flight-distance law (many flights)
    rng = np.random.default_rng(160102)
    m = 200000
    xs = np.full(m, x0)
    mus = np.ones(m)
    dist = np.zeros(m)
    alive = np.ones(m, bool)
    while alive.any():
        i = np.nonzero(alive)[0]
        d = -np.log(rng.random(len(i))) / smaj
        xn = xs[i] + d
        out = xn >= edges[-1]
        dist[i[out]] += edges[-1] - xs[i[out]]
        alive[i[out]] = False
        i2 = i[~out]
        xs[i2] = xn[~out]
        dist[i2] += d[~out]
        rr = np.clip(np.searchsorted(edges, xs[i2], side="right") - 1, 0, 3)
        real = rng.random(len(i2)) < st[rr] / smaj
        alive[i2[real]] = False
    # the probability of crossing the whole cell to the right face uncollided
    lo = np.maximum(edges[:-1], x0)                  # optical depth x0 -> face
    tau = float(np.sum(st * np.clip(edges[1:] - lo, 0.0, None)))
    reach = float(np.mean(dist >= edges[-1] - x0 - 1e-12))
    r.kv("P(no collision to right face), exact", math.exp(-tau), ".5f")
    r.kv("same by delta tracking (2e5)", reach, ".5f")
    r.save("companion/ch16/expected/l_tracking.txt")
    # plot data of the walk (figure ch16-history): event index and x after it
    pts = [[0, x0, "start"]] + [[row[0], row[5], row[6].split("(")[0]] for row in rows]
    write_csv("diagrams/data/ch16-history.csv", ["ev", "x", "event"], pts)


# ----------------------------------------------------------------- l_tallies
def tally_slab(c: float):
    s_t, L, cells, _, n, b, seed = reg("ch16.tally_slab")
    m = model.mgmat(f"c={c}", [s_t], [[c * s_t]])
    g = model.slab_geom([(m, L, cells)], "vacuum", "vacuum")
    res = model.run_fixed(g, n, b, seed, l_workers.beam_source)
    return g, res


def out_tallies():
    s_t, L, cells, cs, n, b, seed = reg("ch16.tally_slab")
    r = Report()
    r.line("Tallies in a one-group slab with a normal beam (Sigma_t = %.2f /cm)" % s_t)
    r.kv("thickness, cells", f"{L:.1f} cm, {cells:d}")
    r.kv("histories", f"{n} x {b} batches")
    h = L / cells
    for c in cs:
        g, res = tally_slab(c)
        tl, tlu = np.mean(res.flux[:, :, 0], axis=0), np.std(res.flux[:, :, 0], axis=0, ddof=1) / math.sqrt(b)
        co, cou = np.mean(res.flux_coll[:, :, 0], axis=0), np.std(res.flux_coll[:, :, 0], axis=0, ddof=1) / math.sqrt(b)
        rows = []
        for i in range(cells):
            x1, x2 = i * h, (i + 1) * h
            exact = (f"{(math.exp(-s_t * x1) - math.exp(-s_t * x2)) / (s_t * h):.5f}"
                     if c == 0 else "-")
            rows.append([f"{x1:.0f}-{x2:.0f}", exact, tl[i], tlu[i] / tl[i], co[i], cou[i] / co[i]])
        r.line()
        r.line(f"scattering ratio c = {c:.1f}: cell-average flux per beam neutron")
        r.table(["cell cm", "exact", "track", "R track", "collision", "R coll"], rows,
                ["s", "s", ".5f", ".2e", ".5f", ".2e"])
        lk, lku = model.batch_mean(res.leak)
        r.kv("transmitted (right face)", f"{lk:.5f} +- {lku:.5f}")
        if c == 0:
            r.kv("exact transmission e^-2", math.exp(-s_t * L), ".5f")
        r.kv("ratio of variances coll/track (mean)", float(np.mean((cou / co) ** 2 / (tlu / tl) ** 2)), ".2f")
    r.save("companion/ch16/expected/l_tallies.txt")


# ---------------------------------------------------------------------- l_vr
def out_vr():
    t, cells, n, b, seed = reg("ch16.shield")
    chains = l_workers.PROCESSES
    _, L1, _ = l_workers.shield_geom(t, cells)
    cases = [("analog", False, False), ("implicit capture", True, False),
             ("splitting", False, True), ("implicit + splitting", True, True)]
    r = Report()
    r.line("Variance reduction: neutrons through %.0f cm of water (EIR two-group)" % t)
    r.kv("fast diffusion length L1 (importance scale)", L1, ".3f", "cm")
    r.kv("importance ratio per cell exp(h/L1)", math.exp(t / cells / L1), ".4f")
    r.kv("histories", f"{n} x {b} batches")
    rows = []
    for name, imp_c, split in cases:
        out = l_workers.run_all(l_workers.shield_chain,
                                [(t, cells, n, b // chains, seed + i, imp_c, split)
                                 for i in range(chains)])
        leak = np.concatenate([o[0] for o in out])
        events = sum(o[1] for o in out)
        mean, sd = model.batch_mean(leak)
        R = sd / mean
        rows.append([name, mean, sd, R, events / (n * b), model.fom(R, events / 1e6)])
    r.table(["method", "transmitted", "std. err.", "R", "events/hist", "FOM"], rows,
            ["s", ".3e", ".1e", ".4f", ".1f", ".1f"])
    r.line("FOM = 1/(R^2 T) with T = events in millions")
    # R comes from b batches, so it is itself known to 1/sqrt(2 b)
    r.kv("relative error of R, 1/sqrt(2 x batches)", 1 / math.sqrt(2 * b), ".3f")
    r.kv("relative error of FOM, twice that", 2 / math.sqrt(2 * b), ".3f")
    R = {row[0]: row[3] for row in rows}
    f = {row[0]: row[5] for row in rows}
    p = rows[2][1]
    r.kv("analog R from sqrt((1-p)/(p N))", math.sqrt((1 - p) / (p * n * b)), ".4f")
    r.kv("splitting: R divided by", R["analog"] / R["splitting"], ".2f")
    r.kv("  worth this many times the histories", (R["analog"] / R["splitting"]) ** 2, ".1f")
    r.kv("  each history longer by", rows[2][4] / rows[0][4], ".1f")
    r.kv("  net gain in FOM", f["splitting"] / f["analog"], ".2f")
    r.kv("implicit: R relative to analog", R["implicit capture"] / R["analog"], ".3f")
    r.kv("  events relative to analog", rows[1][4] / rows[0][4], ".2f")
    r.kv("  FOM relative to analog", f["implicit capture"] / f["analog"], ".2f")
    r.save("companion/ch16/expected/l_vr.txt")


def main():
    out_random()
    out_sampling()
    out_tracking()
    out_tallies()
    out_vr()


if __name__ == "__main__":
    main()
